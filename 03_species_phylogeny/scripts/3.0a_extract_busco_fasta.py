#!/usr/bin/env python3
"""Step 3.0a: Collect single-copy BUSCO amino-acid sequences per orthogroup across assemblies."""

from __future__ import annotations

import argparse
import concurrent.futures
from collections import Counter
from pathlib import Path


def extract_busco_item(busco_filename: str, busco_dir: Path, out_dir: Path) -> tuple[str, int]:
    seq_paths = sorted(
        busco_dir.glob(f"*/run_*/busco_sequences/single_copy_busco_sequences/{busco_filename}")
    )
    records: list[str] = []
    for sp in seq_paths:
        # Directory layout: <busco_dir>/<sample>/run_<lineage>/busco_sequences/single_copy_busco_sequences/<id>.faa
        sample_id = sp.parts[-5]
        with sp.open("r", encoding="utf-8") as fh:
            for line in fh:
                if line.startswith(">"):
                    records.append(f">{sample_id}\n")
                else:
                    records.append(line)

    out_path = out_dir / busco_filename
    out_path.parent.mkdir(parents=True, exist_ok=True)
    with out_path.open("w", encoding="utf-8") as fout:
        fout.writelines(records)
    return busco_filename, len(seq_paths)


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("busco_dir", type=Path, help="Directory containing per-genome BUSCO output folders")
    parser.add_argument("out_dir", type=Path, help="Output directory for per-locus multi-sample FASTAs")
    parser.add_argument("--threads", type=int, default=8, help="Worker threads")
    args = parser.parse_args()

    faa_files = sorted(args.busco_dir.glob("*/run_*/busco_sequences/single_copy_busco_sequences/*.faa"))
    counts = Counter(p.name for p in faa_files)
    if not counts:
        raise FileNotFoundError(f"No single-copy BUSCO *.faa files found under {args.busco_dir}")

    print(f"Found {len(counts)} single-copy BUSCO loci across {args.busco_dir}")
    with concurrent.futures.ThreadPoolExecutor(max_workers=args.threads) as pool:
        futures = [
            pool.submit(extract_busco_item, fname, args.busco_dir, args.out_dir)
            for fname in sorted(counts)
        ]
        for fut in concurrent.futures.as_completed(futures):
            fut.result()
    print(f"Wrote {len(counts)} unaligned BUSCO FASTAs to {args.out_dir}")


if __name__ == "__main__":
    main()
