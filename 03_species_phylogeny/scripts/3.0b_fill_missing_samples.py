#!/usr/bin/env python3
"""Step 3.0b: Filter trimmed BUSCO alignments by missing-taxon ratio and pad missing taxa with gaps."""

from __future__ import annotations

import argparse
from pathlib import Path

from Bio import SeqIO


def discover_samples(busco_dir: Path) -> list[str]:
    summary_files = sorted(busco_dir.glob("*/short_summary*.txt"))
    return sorted({p.parent.name for p in summary_files})


def read_alignment_ids(fasta_path: Path) -> tuple[int, list[str]]:
    seq_len = 0
    seq_ids: list[str] = []
    for rec in SeqIO.parse(str(fasta_path), "fasta"):
        if seq_len == 0:
            seq_len = len(rec.seq)
        seq_ids.append(rec.id)
    return seq_len, seq_ids


def fill_missing_samples(busco_dir: Path, aln_dir: Path, out_dir: Path, max_missing_ratio: float) -> None:
    sample_names = discover_samples(busco_dir)
    n_samples = len(sample_names)
    if n_samples == 0:
        raise FileNotFoundError(f"No */short_summary*.txt files found under {busco_dir}")

    seq_files = sorted(aln_dir.glob("*_aln.clip.faa"))
    out_dir.mkdir(parents=True, exist_ok=True)
    kept = 0
    for seq_file in seq_files:
        seq_len, present_ids = read_alignment_ids(seq_file)
        missing = sorted(set(sample_names) - set(present_ids))
        missing_ratio = len(missing) / n_samples
        if missing_ratio > max_missing_ratio:
            continue

        out_path = out_dir / seq_file.name
        with seq_file.open("r", encoding="utf-8") as fin, out_path.open("w", encoding="utf-8") as fout:
            fout.write(fin.read())
            if missing:
                gap_seq = "-" * seq_len
                for sample_id in missing:
                    fout.write(f">{sample_id}\n{gap_seq}\n")
        kept += 1

    print(f"Retained {kept}/{len(seq_files)} BUSCO alignments (max_missing_ratio={max_missing_ratio:.2f}) -> {out_dir}")


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("busco_dir", type=Path, help="Directory containing per-genome BUSCO folders")
    parser.add_argument("aln_dir", type=Path, help="Directory with *_aln.clip.faa files")
    parser.add_argument("out_dir", type=Path, help="Output directory for gap-padded alignments")
    parser.add_argument("--max-missing-ratio", "-r", type=float, default=0.1, help="Max allowed missing taxa fraction")
    args = parser.parse_args()
    fill_missing_samples(args.busco_dir, args.aln_dir, args.out_dir, args.max_missing_ratio)


if __name__ == "__main__":
    main()
