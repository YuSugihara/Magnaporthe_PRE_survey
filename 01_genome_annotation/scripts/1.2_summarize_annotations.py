#!/usr/bin/env python3
"""Step 1.2: Summarize assembly and geneML annotation statistics across all 106 genomes."""

from __future__ import annotations

import argparse
import csv
import gzip
import statistics
from collections import Counter, defaultdict
from pathlib import Path

from Bio import SeqIO


def compute_assembly_stats(fna_gz: Path) -> tuple[int, int, int, float]:
    """Return (assembly_size_bp, num_contigs, contig_n50_bp, gc_pct)."""
    lengths: list[int] = []
    gc_count = 0
    at_count = 0
    with gzip.open(fna_gz, "rt", encoding="utf-8") as handle:
        for rec in SeqIO.parse(handle, "fasta"):
            seq_str = str(rec.seq).upper()
            lengths.append(len(seq_str))
            gc_count += seq_str.count("G") + seq_str.count("C")
            at_count += seq_str.count("A") + seq_str.count("T")
    total_bp = sum(lengths)
    acgt = gc_count + at_count
    gc_pct = (100.0 * gc_count / acgt) if acgt > 0 else 0.0
    lengths.sort(reverse=True)
    cum = 0
    n50 = 0
    for length in lengths:
        cum += length
        if cum >= total_bp / 2.0:
            n50 = length
            break
    return total_bp, len(lengths), n50, gc_pct


def parse_geneml_gff(gff_gz: Path) -> tuple[int, int, float, float]:
    """Return (gene_count, single_exon_count, mean_exons_per_gene, mean_gene_score)."""
    mrna_scores: list[float] = []
    cds_counts: Counter[str] = Counter()
    mrna_ids: list[str] = []
    with gzip.open(gff_gz, "rt", encoding="utf-8") as handle:
        for line in handle:
            if line.startswith("#") or not line.strip():
                continue
            cols = line.rstrip("\n").split("\t")
            if len(cols) < 9:
                continue
            ftype = cols[2]
            attrs = dict(kv.split("=", 1) for kv in cols[8].split(";") if "=" in kv)
            if ftype == "mRNA":
                mid = attrs.get("ID", "")
                if mid:
                    mrna_ids.append(mid)
                    try:
                        mrna_scores.append(float(cols[5]))
                    except ValueError:
                        pass
            elif ftype == "CDS":
                pid = attrs.get("Parent", "")
                if pid:
                    cds_counts[pid] += 1
    n_genes = len(mrna_ids)
    exon_list = [cds_counts[mid] for mid in mrna_ids]
    n_single = sum(1 for c in exon_list if c == 1)
    mean_exons = (sum(exon_list) / n_genes) if n_genes > 0 else 0.0
    mean_score = (sum(mrna_scores) / len(mrna_scores)) if mrna_scores else 0.0
    return n_genes, n_single, mean_exons, mean_score


def count_protein_stats(prot_gz: Path) -> tuple[int, float]:
    """Return (protein_count, median_length_aa)."""
    lens: list[int] = []
    with gzip.open(prot_gz, "rt", encoding="utf-8") as handle:
        for rec in SeqIO.parse(handle, "fasta"):
            lens.append(len(str(rec.seq).rstrip("*")))
    med = float(statistics.median(lens)) if lens else 0.0
    return len(lens), med


def count_fasta_records(fasta_gz: Path) -> int:
    if not fasta_gz.exists():
        return -1
    count = 0
    with gzip.open(fasta_gz, "rt", encoding="utf-8") as handle:
        for line in handle:
            if line.startswith(">"):
                count += 1
    return count


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--metadata", required=True, help="Path to 1.0_genome_metadata.tsv")
    parser.add_argument("--genome-dir", required=True, help="Read-only directory of *.fna.gz")
    parser.add_argument("--geneml-dir", required=True, help="Directory with gff/cds/protein/log")
    parser.add_argument(
        "--output-tsv",
        default="01_genome_annotation/data/results/1.2_geneml_annotation_stats.tsv",
        help="Output summary TSV",
    )
    args = parser.parse_args()

    genome_dir = Path(args.genome_dir)
    geneml_dir = Path(args.geneml_dir)
    out_path = Path(args.output_tsv)
    out_path.parent.mkdir(parents=True, exist_ok=True)

    with open(args.metadata, encoding="utf-8") as f:
        rows = list(csv.DictReader(f, delimiter="\t"))

    fieldnames = [
        "NCBI_Assembly_Accession",
        "Isolate_ID",
        "Host_Lineage",
        "Clade_Label",
        "Organism_Name",
        "Assembly_Size_bp",
        "Num_Contigs",
        "Contig_N50_bp",
        "GC_Pct",
        "Geneml_Gene_Count",
        "Geneml_Single_Exon_Count",
        "Geneml_Single_Exon_Pct",
        "Geneml_Mean_Exons_Per_Gene",
        "Geneml_Median_Protein_AA",
        "Geneml_Mean_Gene_Score",
    ]

    out_rows = []
    for idx, row in enumerate(rows, 1):
        acc = row["NCBI_Assembly_Accession"]
        prefix = row["Genome_Prefix"]
        fna_gz = genome_dir / row["Genome_File"]
        gff_gz = geneml_dir / "gff" / f"{prefix}_geneml.gff3.gz"
        cds_gz = geneml_dir / "cds" / f"{prefix}_geneml_cds.fasta.gz"
        prot_gz = geneml_dir / "protein" / f"{prefix}_geneml_protein.fasta.gz"

        asm_bp, n_ctg, n50, gc_pct = compute_assembly_stats(fna_gz)
        n_genes, n_single, mean_exons, mean_score = parse_geneml_gff(gff_gz)
        n_prot, med_aa = count_protein_stats(prot_gz)
        n_cds = count_fasta_records(cds_gz)
        assert n_genes == n_prot == n_cds, (
            f"Count mismatch for {acc}: gff={n_genes}, prot={n_prot}, cds={n_cds}"
        )

        out_rows.append(
            {
                "NCBI_Assembly_Accession": acc,
                "Isolate_ID": row["Isolate_ID"],
                "Host_Lineage": row["Host_Lineage"],
                "Clade_Label": row["Clade_Label"],
                "Organism_Name": row["Organism_Name"],
                "Assembly_Size_bp": asm_bp,
                "Num_Contigs": n_ctg,
                "Contig_N50_bp": n50,
                "GC_Pct": f"{gc_pct:.2f}",
                "Geneml_Gene_Count": n_genes,
                "Geneml_Single_Exon_Count": n_single,
                "Geneml_Single_Exon_Pct": f"{(100.0 * n_single / n_genes) if n_genes else 0.0:.2f}",
                "Geneml_Mean_Exons_Per_Gene": f"{mean_exons:.3f}",
                "Geneml_Median_Protein_AA": f"{med_aa:.1f}",
                "Geneml_Mean_Gene_Score": f"{mean_score:.3f}",
            }
        )
        if idx % 20 == 0 or idx == len(rows):
            print(f"Summarized {idx}/{len(rows)} genomes", flush=True)

    with open(out_path, "w", encoding="utf-8", newline="") as f:
        writer = csv.DictWriter(f, fieldnames=fieldnames, delimiter="\t")
        writer.writeheader()
        writer.writerows(out_rows)
    print(f"Wrote {len(out_rows)} rows to {out_path}")


if __name__ == "__main__":
    main()
