#!/usr/bin/env python3
"""Apple Silicon MLX GPU inference backend for geneML.

Translates the Keras Conv1D residual graph and FP32 weights from geneML's default
(or custom) .keras model into an @mx.compile MLX Conv1D residual network while
keeping geneML's sequence preprocessing, Numba gene caller,
dynamic thresholding, locus assignment, and GFF3/FASTA writers.
"""

from __future__ import annotations

import gc
import logging
import os
import time
from concurrent.futures import FIRST_COMPLETED, ProcessPoolExecutor, wait
from multiprocessing import shared_memory

import mlx.core as mx
import numpy as np
from Bio.Seq import reverse_complement
from helperlibs.bio import seqio

import geneml
from geneml.inputs import parse_contigs
from geneml.model_loader import DEFAULT_MODEL_PATH
from geneml.outputs import build_cds_sequences, write_fasta, write_gff_file
from geneml.params import Params, Strand
from geneml.produce_genes import (
    assign_transcripts_to_genes,
    build_transcripts,
    filter_by_dynamic_threshold,
)
from geneml.types import Transcript

logger = logging.getLogger("geneml")


def _build_dna_lut() -> np.ndarray:
    """Build 256-entry ASCII lookup table matching geneML's one-hot encoding."""
    lut = np.zeros((256, 4), dtype=np.float32)
    for ch, vec in (
        ("A", [1.0, 0.0, 0.0, 0.0]),
        ("C", [0.0, 1.0, 0.0, 0.0]),
        ("G", [0.0, 0.0, 1.0, 0.0]),
        ("T", [0.0, 0.0, 0.0, 1.0]),
    ):
        lut[ord(ch)] = vec
        lut[ord(ch.lower())] = vec
    return lut


_DNA_LUT = _build_dna_lut()


class MLXResidualModel:
    """FP32 MLX translation of a geneML Keras Conv1D residual model."""

    def __init__(self, model_path: str | None = None, context_length: int = 800) -> None:
        if not model_path:
            model_path = DEFAULT_MODEL_PATH
        self.context_length = context_length

        os.environ.setdefault("TF_CPP_MIN_LOG_LEVEL", "3")
        from keras.saving import load_model

        km = load_model(model_path, compile=False)
        cfg = km.get_config()
        layer_objs = {layer.name: layer for layer in km.layers}

        ops: list[tuple[str, str, dict, list[str]]] = []
        weights: dict[str, tuple] = {}

        for lcfg in cfg["layers"]:
            name = lcfg["name"]
            cls = lcfg["class_name"]
            lc = lcfg["config"]
            parents: list[str] = []
            for node in lcfg.get("inbound_nodes", []):
                for arg in node.get("args", []):
                    if isinstance(arg, dict) and arg.get("class_name") == "__keras_tensor__":
                        parents.append(arg["config"]["keras_history"][0])
                    elif isinstance(arg, list):
                        for item in arg:
                            if isinstance(item, dict) and item.get("class_name") == "__keras_tensor__":
                                parents.append(item["config"]["keras_history"][0])
            ops.append((name, cls, lc, parents))
            kl = layer_objs[name]

            if cls == "Conv1D":
                w, b = kl.get_weights()
                k = int(w.shape[0])
                d = int(lc["dilation_rate"][0])
                pad = (d * (k - 1)) // 2 if lc["padding"] == "same" else 0
                weights[name] = (
                    mx.array(w.transpose(2, 0, 1).astype(np.float32, copy=True)),
                    mx.array(b.astype(np.float32, copy=True)),
                    pad,
                    d,
                )
            elif cls == "BatchNormalization":
                gamma, beta, mean, var = kl.get_weights()
                eps = float(lc["epsilon"])
                scale = gamma / np.sqrt(var + eps)
                shift = beta - mean * scale
                weights[name] = (
                    mx.array(scale.astype(np.float32)),
                    mx.array(shift.astype(np.float32)),
                )

        @mx.compile
        def _forward(x: mx.array) -> mx.array:
            tensors: dict[str, mx.array] = {}
            for name, cls, lc, parents in ops:
                if cls == "InputLayer":
                    tensors[name] = x
                elif cls == "Conv1D":
                    w, b, pad, d = weights[name]
                    y = mx.conv1d(tensors[parents[0]], w, stride=1, padding=pad, dilation=d) + b
                    if lc.get("activation") == "softmax":
                        y = mx.softmax(y, axis=-1)
                    tensors[name] = y
                elif cls == "BatchNormalization":
                    sc, sh = weights[name]
                    tensors[name] = tensors[parents[0]] * sc + sh
                elif cls == "Activation":
                    tensors[name] = mx.maximum(tensors[parents[0]], 0.0)
                elif cls == "Add":
                    tensors[name] = tensors[parents[0]] + tensors[parents[1]]
                elif cls == "Cropping1D":
                    c0, c1 = lc["cropping"]
                    t = tensors[parents[0]]
                    tensors[name] = t[:, c0 : t.shape[1] - c1, :]
                else:
                    raise ValueError(f"Unsupported Keras layer class: {cls}")
            return tensors[ops[-1][0]]

        self._forward = _forward
        dummy = mx.zeros((1, 2000 + context_length, 4), dtype=mx.float32)
        mx.eval(self._forward(dummy))

    def predict_sequence(
        self,
        seq: str,
        chunk_size: int = 250000,
        batch_size: int = 8,
    ) -> np.ndarray:
        """Predict (7, len(seq)) FP32 probability matrix matching geneML chunking/padding."""
        seq_len = len(seq)
        if seq_len == 0:
            raise ValueError("Cannot run the model on an empty sequence")

        pad = self.context_length // 2
        seq_bytes = np.frombuffer(seq.encode("ascii"), dtype=np.uint8)
        one_hot_full = _DNA_LUT[seq_bytes]

        chunks: list[tuple[int, int, int, int, int, int]] = []
        for start in range(0, seq_len, chunk_size):
            end = min(seq_len, start + chunk_size)
            ps = max(0, start - pad)
            pe = min(seq_len, end + pad)
            chunks.append((start, end, ps, pe, start - ps, end - ps))

        out = np.empty((7, seq_len), dtype=np.float32)
        for i in range(0, len(chunks), batch_size):
            batch = chunks[i : i + batch_size]
            max_in_len = max((pe - ps) + 2 * pad for _, _, ps, pe, _, _ in batch)
            arr = np.zeros((len(batch), max_in_len, 4), dtype=np.float32)
            for bi, (_, _, ps, pe, _, _) in enumerate(batch):
                span = pe - ps
                arr[bi, pad : pad + span, :] = one_hot_full[ps:pe, :]
            xt = mx.array(arr)
            yt = self._forward(xt)
            mx.eval(yt)
            ynp = np.asarray(yt)
            for bi, (start, end, _, _, rs, re) in enumerate(batch):
                out[:, start:end] = ynp[bi, rs:re, :].T
        return out


def _call_contig_from_shm(
    contig_id: str,
    seq: str,
    rc_seq: str | None,
    fwd_shm_name: str | None,
    fwd_shape: tuple[int, int] | None,
    rev_shm_name: str | None,
    rev_shape: tuple[int, int] | None,
    params: Params,
) -> tuple[str, list[Transcript]]:
    """Run geneML's build_transcripts using shared memory score arrays."""
    fwd_shm = rev_shm = None
    try:
        preds = None
        rc_preds = None
        if fwd_shm_name is not None and fwd_shape is not None:
            fwd_shm = shared_memory.SharedMemory(name=fwd_shm_name)
            preds = np.ndarray(fwd_shape, dtype=np.float32, buffer=fwd_shm.buf)
        if rev_shm_name is not None and rev_shape is not None:
            rev_shm = shared_memory.SharedMemory(name=rev_shm_name)
            rc_preds = np.ndarray(rev_shape, dtype=np.float32, buffer=rev_shm.buf)
        transcripts = build_transcripts(preds, rc_preds, seq, rc_seq, contig_id, params)
        return contig_id, transcripts
    finally:
        if fwd_shm is not None:
            fwd_shm.close()
        if rev_shm is not None:
            rev_shm.close()


def _to_shm(arr: np.ndarray) -> tuple[shared_memory.SharedMemory, tuple[int, int]]:
    shm = shared_memory.SharedMemory(create=True, size=arr.nbytes)
    buf = np.ndarray(arr.shape, dtype=arr.dtype, buffer=shm.buf)
    buf[:] = arr
    return shm, arr.shape


def _cleanup_shm(handles: list[shared_memory.SharedMemory | None]) -> None:
    for s in handles:
        if s is not None:
            try:
                s.close()
            except Exception:
                pass
            try:
                s.unlink()
            except Exception:
                pass


def run_geneml_mlx(
    inpath: str,
    outpath: str,
    genes_path: str | None,
    proteins_path: str | None,
    gene_id_prefix: str | None,
    max_transcripts: int = 1,
    num_cpu_workers: int = 12,
    chunk_size: int = 250000,
    batch_size: int = 8,
    log_path: str | None = None,
    mlx_model: MLXResidualModel | None = None,
    executor: ProcessPoolExecutor | None = None,
) -> dict:
    """Run geneML end-to-end using MLX GPU CNN + bounded-window CPU Numba gene calling."""
    t0 = time.time()
    basepath = os.path.splitext(outpath)[0]
    params = Params(
        min_intron_size=10,
        max_intron_size=400,
        cds_start_min_score=0.01,
        cds_end_min_score=0.01,
        exon_start_min_score=0.01,
        exon_end_min_score=0.01,
        min_gene_score=0.5,
        gene_candidates=5000,
        model_path=None,
        context_length=800,
        strand=Strand.BOTH,
        contigs_filter=None,
        output_segs=False,
        output_genes=genes_path,
        output_proteins=proteins_path,
        num_cores=num_cpu_workers,
        debug=False,
        verbose=False,
        basepath=basepath,
        inpath=inpath,
        outpath=outpath,
        single_recurse_max_num_ops=100000,
        recurse_region_max_num_ops=200000,
        max_transcripts=max_transcripts,
        allow_opposite_strand_overlaps=True,
        intron_penalty=0.0,
        min_exon_size=1,
        max_exon_size=30000,
        dynamic_scoring=True,
        gene_id_prefix=gene_id_prefix,
        mask_repeats=False,
        mask_repeats_min_len=None,
    )

    contigs, genome_size = parse_contigs(
        params.inpath, params.contigs_filter, params.mask_repeats, params.mask_repeats_min_len
    )
    if params.dynamic_scoring and genome_size < 100_000:
        params = params._replace(dynamic_scoring=False)

    if mlx_model is None:
        mlx_model = MLXResidualModel(params.model_path, params.context_length)

    own_pool = executor is None
    if own_pool:
        import multiprocessing as mp
        ctx = mp.get_context("spawn")
        executor = ProcessPoolExecutor(
            max_workers=max(1, min(num_cpu_workers, len(contigs))),
            mp_context=ctx,
        )

    contig_order = list(contigs.keys())
    ordered = sorted(contigs.items(), key=lambda x: len(x[1]), reverse=True)
    max_in_flight = max(4, num_cpu_workers * 2)

    in_flight: dict = {}
    transcripts_by_contig: dict[str, list[Transcript]] = {}
    t_cnn_total = 0.0

    def drain_completed(wait_all: bool = False) -> None:
        if not in_flight:
            return
        done, _ = wait(
            list(in_flight.keys()),
            return_when="ALL_COMPLETED" if wait_all else FIRST_COMPLETED,
        )
        for fut in done:
            cid, fwd_shm, rev_shm = in_flight.pop(fut)
            try:
                _, tr_list = fut.result()
                transcripts_by_contig[cid] = tr_list
            finally:
                _cleanup_shm([fwd_shm, rev_shm])

    try:
        for contig_id, seq in ordered:
            if len(seq) == 0:
                transcripts_by_contig[contig_id] = []
                continue
            while len(in_flight) >= max_in_flight:
                drain_completed(wait_all=False)

            tc0 = time.time()
            preds = mlx_model.predict_sequence(seq, chunk_size=chunk_size, batch_size=batch_size)
            rc_seq = reverse_complement(seq)
            rc_preds = mlx_model.predict_sequence(rc_seq, chunk_size=chunk_size, batch_size=batch_size)
            t_cnn_total += time.time() - tc0

            fwd_shm, fwd_shape = _to_shm(preds)
            rev_shm, rev_shape = _to_shm(rc_preds)
            del preds, rc_preds

            fut = executor.submit(
                _call_contig_from_shm,
                contig_id,
                seq,
                rc_seq,
                fwd_shm.name,
                fwd_shape,
                rev_shm.name,
                rev_shape,
                params,
            )
            in_flight[fut] = (contig_id, fwd_shm, rev_shm)

        drain_completed(wait_all=True)
    except Exception:
        for _, fwd_shm, rev_shm in in_flight.values():
            _cleanup_shm([fwd_shm, rev_shm])
        raise
    finally:
        if own_pool:
            executor.shutdown(wait=True)

    transcripts_by_contig = {cid: transcripts_by_contig[cid] for cid in contig_order}
    if params.dynamic_scoring:
        transcripts_by_contig = filter_by_dynamic_threshold(transcripts_by_contig, params.min_gene_score)

    genes_by_contig = assign_transcripts_to_genes(transcripts_by_contig, params.gene_id_prefix)
    all_genes = [g for cid in contig_order for g in genes_by_contig.get(cid, [])]
    mean_score = sum(g.score for g in all_genes) / len(all_genes) if all_genes else 0.0

    if genes_by_contig:
        write_gff_file(contigs, genes_by_contig, params.outpath, mean_score)
        if params.output_genes or params.output_proteins:
            original_contigs = {record.id: str(record.seq) for record in seqio.parse(params.inpath)}
            cdses_by_tx = build_cds_sequences(original_contigs, genes_by_contig)
            if params.output_genes:
                write_fasta(cdses_by_tx, params.output_genes, sequence_type="cds")
            if params.output_proteins:
                write_fasta(cdses_by_tx, params.output_proteins, sequence_type="protein")

    elapsed = time.time() - t0
    if log_path:
        os.makedirs(os.path.dirname(log_path), exist_ok=True)
        with open(log_path, "w", encoding="utf-8") as lf:
            lf.write(f"geneML version: {geneml.__version__}\n")
            lf.write("backend: Apple MLX FP32 GPU + CPU Numba gene caller\n")
            lf.write(params.to_log_ini() + "\n")
            lf.write(f"num_contigs = {len(contigs)}\n")
            lf.write(f"genome_size_bp = {genome_size}\n")
            lf.write(f"total_predicted_genes = {len(all_genes)}\n")
            lf.write(f"mean_gene_score = {mean_score:.4f}\n")
            lf.write(f"cnn_time_s = {t_cnn_total:.2f}\n")
            lf.write(f"total_time_s = {elapsed:.2f}\n")

    if hasattr(mx, "clear_cache"):
        mx.clear_cache()
    gc.collect()
    return {
        "genome_size_bp": genome_size,
        "num_contigs": len(contigs),
        "num_genes": len(all_genes),
        "mean_gene_score": mean_score,
        "cnn_time_s": t_cnn_total,
        "total_time_s": elapsed,
    }
