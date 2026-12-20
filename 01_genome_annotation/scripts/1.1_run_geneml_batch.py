#!/usr/bin/env python3
"""Step 1.1: Annotate all 106 Magnaporthe genomes with geneML (--max-transcripts 1).

Reads compressed assemblies (.fna.gz) strictly read-only from --genome-dir,
decompresses one genome at a time into --work-dir, runs geneML (using either
the Apple MLX GPU + CPU Numba hybrid backend or stock CPU geneml), writes
atomic gzipped gff3/cds/protein/log files to --output-dir, and deletes each
temporary decompressed FASTA immediately.
"""

from __future__ import annotations

import argparse
import csv
import gzip
import multiprocessing as mp
import os
import shutil
import subprocess
import sys
import time
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path

SCRIPT_DIR = Path(__file__).resolve().parent
if str(SCRIPT_DIR) not in sys.path:
    sys.path.insert(0, str(SCRIPT_DIR))


def gzip_file_atomic(src: Path, dst: Path) -> None:
    dst.parent.mkdir(parents=True, exist_ok=True)
    tmp = dst.with_suffix(dst.suffix + ".tmp")
    with open(src, "rb") as fin, gzip.open(tmp, "wb", compresslevel=6) as fout:
        shutil.copyfileobj(fin, fout, length=1024 * 1024)
    os.replace(tmp, dst)


def outputs_complete(out_dir: Path, prefix: str) -> tuple[Path, Path, Path, Path, bool]:
    gff_gz = out_dir / "gff" / f"{prefix}_geneml.gff3.gz"
    cds_gz = out_dir / "cds" / f"{prefix}_geneml_cds.fasta.gz"
    prot_gz = out_dir / "protein" / f"{prefix}_geneml_protein.fasta.gz"
    log_gz = out_dir / "log" / f"{prefix}_geneml.log.gz"
    ready = all(p.exists() and p.stat().st_size > 0 for p in (gff_gz, cds_gz, prot_gz, log_gz))
    return gff_gz, cds_gz, prot_gz, log_gz, ready


def run_stock_cpu(
    geneml_bin: str,
    fasta_path: Path,
    tmp_prefix: Path,
    acc: str,
    max_transcripts: int,
    cores: int,
) -> tuple[Path, Path, Path, Path]:
    gff_out = Path(f"{tmp_prefix}.gff3")
    cds_out = Path(f"{tmp_prefix}.cds.fasta")
    prot_out = Path(f"{tmp_prefix}.protein.fasta")
    log_out = Path(f"{tmp_prefix}.log")
    cmd = [
        geneml_bin,
        str(fasta_path),
        "-o", str(gff_out),
        "-g", str(cds_out),
        "-p", str(prot_out),
        "--max-transcripts", str(max_transcripts),
        "--gene-id-prefix", acc,
        "-c", str(cores),
    ]
    res = subprocess.run(cmd, capture_output=True, text=True, check=False)
    if res.returncode != 0:
        raise RuntimeError(f"geneml failed ({res.returncode}): {res.stderr[-1000:]}")
    return gff_out, cds_out, prot_out, log_out


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--metadata", required=True, help="Path to 1.0_genome_metadata.tsv")
    parser.add_argument("--genome-dir", required=True, help="Read-only directory of *.fna.gz")
    parser.add_argument("--output-dir", required=True, help="Output dataset root (creates gff/cds/protein/log)")
    parser.add_argument("--work-dir", default="01_genome_annotation/work/tmp_genomes", help="Temp working dir")
    parser.add_argument("--backend", choices=["mlx", "cpu"], default="mlx")
    parser.add_argument("--workers", type=int, default=12, help="CPU Numba workers (mlx) or CPU cores per job (cpu)")
    parser.add_argument("--max-transcripts", type=int, default=1)
    parser.add_argument("--geneml-bin", default="geneml", help="Path to stock geneml CLI when --backend cpu")
    parser.add_argument("--limit", type=int, default=0, help="Optional max genomes to process (0 = all)")
    args = parser.parse_args()

    genome_dir = Path(args.genome_dir)
    out_dir = Path(args.output_dir)
    work_dir = Path(args.work_dir)
    work_dir.mkdir(parents=True, exist_ok=True)
    for sub in ("gff", "cds", "protein", "log"):
        (out_dir / sub).mkdir(parents=True, exist_ok=True)

    with open(args.metadata, encoding="utf-8") as f:
        rows = list(csv.DictReader(f, delimiter="\t"))
    if args.limit > 0:
        rows = rows[: args.limit]

    total = len(rows)
    todo = []
    for idx, row in enumerate(rows, 1):
        prefix = row["Genome_Prefix"]
        _, _, _, _, ready = outputs_complete(out_dir, prefix)
        if not ready:
            todo.append((idx, row))

    print(f"Total genomes: {total} | Already done: {total - len(todo)} | Remaining: {len(todo)}", flush=True)
    if not todo:
        return

    mlx_model = None
    pool = None
    if args.backend == "mlx":
        from geneml_mlx import MLXResidualModel, run_geneml_mlx
        t_init = time.time()
        mlx_model = MLXResidualModel()
        print(f"Initialized MLXResidualModel in {time.time() - t_init:.2f}s", flush=True)
        ctx = mp.get_context("spawn")
        pool = ProcessPoolExecutor(max_workers=args.workers, mp_context=ctx)

    t_batch0 = time.time()
    done_now = 0
    try:
        for idx, row in todo:
            acc = row["NCBI_Assembly_Accession"]
            iso = row["Isolate_ID"]
            gfile = row["Genome_File"]
            prefix = row["Genome_Prefix"]
            src_gz = genome_dir / gfile
            if not src_gz.exists():
                raise FileNotFoundError(f"Missing genome file: {src_gz}")

            gff_gz, cds_gz, prot_gz, log_gz, _ = outputs_complete(out_dir, prefix)
            tmp_fna = work_dir / f"{prefix}.fna"
            tmp_out_prefix = work_dir / f"{prefix}_out"
            gff_tmp = Path(f"{tmp_out_prefix}.gff3")
            cds_tmp = Path(f"{tmp_out_prefix}.cds.fasta")
            prot_tmp = Path(f"{tmp_out_prefix}.protein.fasta")
            log_tmp = Path(f"{tmp_out_prefix}.log")

            t_g0 = time.time()
            try:
                with gzip.open(src_gz, "rb") as fin, open(tmp_fna, "wb") as fout:
                    shutil.copyfileobj(fin, fout, length=1024 * 1024)

                if args.backend == "mlx":
                    res = run_geneml_mlx(
                        inpath=str(tmp_fna),
                        outpath=str(gff_tmp),
                        genes_path=str(cds_tmp),
                        proteins_path=str(prot_tmp),
                        gene_id_prefix=acc,
                        max_transcripts=args.max_transcripts,
                        num_cpu_workers=args.workers,
                        chunk_size=250000,
                        batch_size=8,
                        log_path=str(log_tmp),
                        mlx_model=mlx_model,
                        executor=pool,
                    )
                    n_genes = res["num_genes"]
                else:
                    gff_tmp, cds_tmp, prot_tmp, log_tmp = run_stock_cpu(
                        args.geneml_bin, tmp_fna, tmp_out_prefix, acc, args.max_transcripts, args.workers
                    )
                    n_genes = sum(1 for line in open(prot_tmp, encoding="utf-8") if line.startswith(">"))

                gzip_file_atomic(gff_tmp, gff_gz)
                gzip_file_atomic(cds_tmp, cds_gz)
                gzip_file_atomic(prot_tmp, prot_gz)
                gzip_file_atomic(log_tmp, log_gz)

                done_now += 1
                dt = time.time() - t_g0
                avg = (time.time() - t_batch0) / done_now
                rem = len(todo) - done_now
                eta_min = (avg * rem) / 60.0
                print(
                    f"[{idx}/{total}] {acc} ({iso}): genes={n_genes} time={dt:.1f}s | "
                    f"avg={avg:.1f}s/genome ETA={eta_min:.1f}m",
                    flush=True,
                )
            finally:
                for p in (tmp_fna, gff_tmp, cds_tmp, prot_tmp, log_tmp):
                    if p.exists():
                        p.unlink()
    finally:
        if pool is not None:
            pool.shutdown(wait=True)

    print(f"Batch complete: processed {done_now} genomes in {(time.time() - t_batch0) / 60.0:.2f} min.", flush=True)


if __name__ == "__main__":
    main()
