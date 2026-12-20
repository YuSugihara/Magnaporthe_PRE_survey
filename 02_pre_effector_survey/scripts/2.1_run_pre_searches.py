#!/usr/bin/env python3
"""Step 2.1: Run miniprot, tblastn, and geneML blastp searches for PRE1-PRE7 across 106 genomes."""

from __future__ import annotations

import argparse
import csv
import gzip
import os
import shutil
import subprocess
import time
from pathlib import Path


def resolve_tool(name: str, bin_dir: str | None) -> str:
    if bin_dir:
        cand = Path(bin_dir) / name
        if cand.exists():
            return str(cand)
    found = shutil.which(name)
    if found:
        return found
    raise FileNotFoundError(f"Required executable '{name}' not found in PATH or --bin-dir")


def run_cmd(cmd: list[str], stdout_path: Path | None = None) -> None:
    if stdout_path is not None:
        stdout_path.parent.mkdir(parents=True, exist_ok=True)
        with open(stdout_path, "w", encoding="utf-8") as fout:
            res = subprocess.run(cmd, stdout=fout, stderr=subprocess.PIPE, text=True, check=False)
    else:
        res = subprocess.run(cmd, capture_output=True, text=True, check=False)
    if res.returncode != 0:
        raise RuntimeError(f"Command failed ({res.returncode}): {' '.join(cmd)}\n{res.stderr[-1000:]}")


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--metadata", required=True, help="Path to 1.0_genome_metadata.tsv")
    parser.add_argument("--pres-fasta", required=True, help="Path to 2.0_PREs.fasta")
    parser.add_argument("--genome-dir", required=True, help="Read-only directory of *.fna.gz")
    parser.add_argument("--geneml-dir", required=True, help="geneML dataset directory (with protein/)")
    parser.add_argument("--work-dir", default="02_pre_effector_survey/work", help="Working output dir")
    parser.add_argument("--threads", type=int, default=8, help="Threads for miniprot/tblastn/blastp")
    parser.add_argument("--bin-dir", default="", help="Optional bin directory containing bioinformatics tools")
    args = parser.parse_args()

    bin_dir = args.bin_dir or None
    miniprot_bin = resolve_tool("miniprot", bin_dir)
    gffread_bin = resolve_tool("gffread", bin_dir)
    makeblastdb_bin = resolve_tool("makeblastdb", bin_dir)
    tblastn_bin = resolve_tool("tblastn", bin_dir)
    blastp_bin = resolve_tool("blastp", bin_dir)

    genome_dir = Path(args.genome_dir)
    geneml_dir = Path(args.geneml_dir)
    work_dir = Path(args.work_dir)
    pres_fasta = Path(args.pres_fasta)

    mp_gff_dir = work_dir / "miniprot_gff"
    mp_cds_dir = work_dir / "miniprot_cds"
    mp_prot_dir = work_dir / "miniprot_protein"
    tbl_dir = work_dir / "tblastn"
    blp_dir = work_dir / "geneml_blastp"
    done_dir = work_dir / ".done"
    tmp_dir = work_dir / "tmp_search"
    for d in (mp_gff_dir, mp_cds_dir, mp_prot_dir, tbl_dir, blp_dir, done_dir, tmp_dir):
        d.mkdir(parents=True, exist_ok=True)

    with open(args.metadata, encoding="utf-8") as f:
        rows = list(csv.DictReader(f, delimiter="\t"))

    total = len(rows)
    t0 = time.time()
    processed = 0

    for idx, row in enumerate(rows, 1):
        acc = row["NCBI_Assembly_Accession"]
        iso = row["Isolate_ID"]
        prefix = row["Genome_Prefix"]
        done_flag = done_dir / f"{prefix}.done"
        if done_flag.exists():
            continue

        fna_gz = genome_dir / row["Genome_File"]
        prot_gz = geneml_dir / "protein" / f"{prefix}_geneml_protein.fasta.gz"
        if not fna_gz.exists():
            raise FileNotFoundError(f"Missing genome: {fna_gz}")
        if not prot_gz.exists():
            raise FileNotFoundError(f"Missing geneML proteome: {prot_gz}")

        tmp_fna = tmp_dir / f"{prefix}.fna"
        tmp_clean_gff = tmp_dir / f"{prefix}_nopaf.gff"
        tmp_nucl_db = tmp_dir / f"{prefix}_nucldb"
        tmp_prot_faa = tmp_dir / f"{prefix}_geneml.faa"
        tmp_prot_db = tmp_dir / f"{prefix}_protdb"

        mp_gff_out = mp_gff_dir / f"{prefix}_miniprot.gff"
        mp_cds_out = mp_cds_dir / f"{prefix}_miniprot.cds.fasta"
        mp_prot_out = mp_prot_dir / f"{prefix}_miniprot.protein.fasta"
        tbl_out = tbl_dir / f"{prefix}_tblastn.tsv"
        blp_out = blp_dir / f"{prefix}_blastp.tsv"

        try:
            # Decompress genome
            with gzip.open(fna_gz, "rb") as fin, open(tmp_fna, "wb") as fout:
                shutil.copyfileobj(fin, fout, length=1024 * 1024)

            # 1. miniprot (preserve full output including ##PAF lines)
            run_cmd(
                [
                    miniprot_bin,
                    "-t", str(args.threads),
                    "-G", "3k",
                    "--gff",
                    "--outs=0.5",
                    "-p", "0.3",
                    "-P", f"{prefix}_",
                    str(tmp_fna),
                    str(pres_fasta),
                ],
                stdout_path=mp_gff_out,
            )

            # Strip ##PAF for gffread extraction
            with open(mp_gff_out, encoding="utf-8") as fin, open(tmp_clean_gff, "w", encoding="utf-8") as fout:
                for line in fin:
                    if not line.startswith("##PAF"):
                        fout.write(line)

            run_cmd([gffread_bin, "-y", str(mp_prot_out), "-g", str(tmp_fna), str(tmp_clean_gff)])
            run_cmd([gffread_bin, "-x", str(mp_cds_out), "-g", str(tmp_fna), str(tmp_clean_gff)])

            # 2. tblastn against genome
            run_cmd([makeblastdb_bin, "-in", str(tmp_fna), "-dbtype", "nucl", "-out", str(tmp_nucl_db)])
            run_cmd(
                [
                    tblastn_bin,
                    "-query", str(pres_fasta),
                    "-db", str(tmp_nucl_db),
                    "-evalue", "1e-2",
                    "-seg", "no",
                    "-num_threads", str(args.threads),
                    "-outfmt",
                    "6 qseqid sseqid pident length mismatch gapopen qstart qend sstart send evalue bitscore qlen slen sframe sseq",
                ],
                stdout_path=tbl_out,
            )

            # 3. blastp against geneML proteome
            with gzip.open(prot_gz, "rb") as fin, open(tmp_prot_faa, "wb") as fout:
                shutil.copyfileobj(fin, fout, length=1024 * 1024)
            run_cmd([makeblastdb_bin, "-in", str(tmp_prot_faa), "-dbtype", "prot", "-out", str(tmp_prot_db)])
            run_cmd(
                [
                    blastp_bin,
                    "-query", str(pres_fasta),
                    "-db", str(tmp_prot_db),
                    "-evalue", "1e-2",
                    "-seg", "no",
                    "-num_threads", str(args.threads),
                    "-outfmt",
                    "6 qseqid sseqid pident length mismatch gapopen qstart qend sstart send evalue bitscore qlen slen",
                ],
                stdout_path=blp_out,
            )

            done_flag.write_text("ok\n", encoding="utf-8")
            processed += 1
            if processed % 10 == 0 or idx == total:
                elapsed = time.time() - t0
                print(f"[{idx}/{total}] {acc} ({iso}) done ({elapsed:.1f}s elapsed)", flush=True)
        finally:
            for p in tmp_dir.glob(f"{prefix}*"):
                if p.is_file():
                    p.unlink()

    print(f"PRE homology searches complete: {processed} newly processed, {total} total.")


if __name__ == "__main__":
    main()
