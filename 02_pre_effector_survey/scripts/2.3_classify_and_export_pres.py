#!/usr/bin/env python3
"""Step 2.3: Classify PRE1-PRE7 loci across 106 Magnaporthe genomes and export curated FASTAs.

Four-state classification derived from geneML, miniprot, tblastn,
best-hit + flanking-synteny checks, and genomic DNA integrity checks:
  - Intact                (conserved >=70% id 1-exon orthologue incl. repeat variants/rescues,
                           or <70% id syntenic/best-hit 1-exon geneML orthologue)
  - Disrupted             (putative frameshift, nonsense mutation, pseudo-intron, or start loss)
  - Incomplete (assembly) (internal N-gap in CDS, contig-edge truncation, or flanking N-gap break)
  - Missing               (no orthologous locus detected)
"""

from __future__ import annotations

import argparse
import csv
from collections import Counter, defaultdict
from pathlib import Path

from Bio import SeqIO

STATUS_ORDER = [
    "Intact",
    "Disrupted",
    "Incomplete (assembly)",
    "Missing",
]


def to_int(val: str, default: int = 0) -> int:
    try:
        return int(float(val))
    except (TypeError, ValueError):
        return default


def to_float(val: str, default: float = 0.0) -> float:
    try:
        return float(val)
    except (TypeError, ValueError):
        return default


def classify_row(row: dict) -> tuple[str, str, str, str, str]:
    """Return (Status, Classification_Detail, Sequence_Source, Protein_Seq, CDS_Seq)."""
    qlen = to_int(row["Query_Length_AA"], 0)
    prim_reg = row["Primary_Locus_Region"].strip()

    mp_id_pct = to_float(row["Miniprot_Identity"], 0.0) * 100.0
    mp_qcov = to_float(row["Miniprot_Query_Cov"], 0.0)
    mp_ex = to_int(row["Miniprot_Exons"], 0)
    mp_fs = to_int(row["Miniprot_Frameshift_Count"], 0)
    mp_ist = to_int(row["Miniprot_Internal_Stop_Count"], 0)
    mp_start = row["Miniprot_Has_Start"].strip()
    mp_stop = row["Miniprot_Has_Stop"].strip()
    mp_prot = row["Miniprot_Protein_Seq"].strip()
    mp_cds = row["Miniprot_CDS_Seq"].strip()

    tbl_pid = to_float(row["Tblastn_Pident"], 0.0)
    tbl_qcov = to_float(row["Tblastn_Qcov"], 0.0)
    tbl_ev = to_float(row["Tblastn_Evalue"], 1.0)
    tbl_ist = row["Tblastn_Has_Internal_Stop"].strip()

    gm_id = row["Geneml_Gene_ID"].strip()
    gm_ex = to_int(row["Geneml_Exons"], 0)
    gm_sc = to_float(row["Geneml_Score"], 0.0)
    gm_start = row["Geneml_Has_Start"].strip()
    gm_stop = row["Geneml_Has_Stop"].strip()
    gm_ist = to_int(row["Geneml_Internal_Stop_Count"], 0)
    gm_len = to_int(row["Geneml_Protein_Len"], 0)
    gm_prot = row["Geneml_Protein_Seq"].strip()
    gm_cds = row["Geneml_CDS_Seq"].strip()
    blp_pid = to_float(row["Geneml_Blastp_Pident"], 0.0)
    blp_qcov = to_float(row["Geneml_Blastp_Qcov"], 0.0)
    blp_ev = to_float(row["Geneml_Blastp_Evalue"], 1.0)

    syn = to_int(row["Syntenic_Flanks_Count"], 0)
    is_rbh = row["Is_Ref_RBH"].strip() == "yes"
    n_in_cds = to_int(row["Assembly_N_Count_In_CDS"], 0)
    has_n_flank = row["Has_Assembly_N_In_Flank100"].strip() == "yes"
    edge_dist = to_int(row["Dist_To_Contig_Edge_bp"], 999999)
    orf_aa = to_int(row["Single_Exon_ORF_AA"], 0)

    max_id = max(mp_id_pct, tbl_pid, blp_pid)
    max_qcov = max(mp_qcov, tbl_qcov, blp_qcov)

    # Best available sequences for non-Missing fallback
    if gm_prot:
        fb_src, fb_prot, fb_cds = "geneML", gm_prot, gm_cds
    elif mp_prot:
        fb_src, fb_prot, fb_cds = "miniprot", mp_prot, mp_cds
    else:
        fb_src, fb_prot, fb_cds = "none", "", ""

    # 1. Missing
    if not prim_reg:
        return "Missing", "Not detected", "none", "", ""
    if max_id < 70.0 and syn == 0 and not is_rbh and tbl_ev > 1e-10 and blp_ev > 1e-10:
        return "Missing", "Below orthology threshold", "none", "", ""

    # 2. Incomplete (assembly)
    if n_in_cds > 0:
        return "Incomplete (assembly)", "Internal assembly N gap", fb_src, fb_prot, fb_cds

    has_complete_1ex_orf = (
        orf_aa >= 0.90 * qlen
        and (
            (gm_id != "" and gm_ex == 1 and gm_start == "yes" and gm_stop == "yes" and gm_ist == 0 and gm_len >= 0.85 * qlen)
            or (mp_ex == 1 and mp_fs == 0 and mp_ist == 0 and mp_start == "yes" and mp_stop == "yes" and mp_qcov >= 0.95)
        )
    )
    if edge_dist <= 50 and not has_complete_1ex_orf:
        return "Incomplete (assembly)", "Truncated at contig end", fb_src, fb_prot, fb_cds

    if has_n_flank and (mp_start == "no" or mp_stop == "no") and mp_fs == 0 and orf_aa < 0.80 * qlen:
        return "Incomplete (assembly)", "Truncated at flanking assembly N gap", fb_src, fb_prot, fb_cds

    # 3. Intact (conserved >= 70% id)
    if max_id >= 70.0:
        gm_intact = (
            gm_id != ""
            and gm_ex == 1
            and gm_start == "yes"
            and gm_stop == "yes"
            and gm_ist == 0
            and mp_fs == 0
            and mp_ist == 0
            and tbl_ist != "yes"
            and gm_len >= 0.85 * qlen
            and blp_qcov >= 0.80
        )
        if gm_intact:
            subcat = "Complete 1-exon gene" if abs(gm_len - qlen) <= 15 else "Complete 1-exon gene (length variant)"
            return "Intact", subcat, "geneML", gm_prot, gm_cds

        mp_rescue = (
            gm_id == ""
            and edge_dist <= 300
            and mp_ex == 1
            and mp_fs == 0
            and mp_ist == 0
            and mp_start == "yes"
            and mp_stop == "yes"
            and mp_qcov >= 0.95
            and orf_aa >= 0.95 * qlen
        )
        if mp_rescue:
            return "Intact", "Complete 1-exon gene (near contig end)", "miniprot_rescue", mp_prot, mp_cds

    # 3b. Intact (< 70% id, confirmed synteny/best-hit, clean 1-exon geneML model)
    if max_id < 70.0 and (syn >= 1 or is_rbh):
        div_intact = (
            gm_id != ""
            and gm_ex == 1
            and gm_start == "yes"
            and gm_stop == "yes"
            and gm_ist == 0
            and mp_fs == 0
            and tbl_ist != "yes"
            and gm_sc >= 0.80
            and gm_len >= 0.70 * qlen
        )
        if div_intact:
            subcat = (
                "Single-exon homologue (<70% identity)"
                if max_qcov >= 0.50
                else "Single-exon homologue (<70% identity, N-terminal similarity)"
            )
            return "Intact", subcat, "geneML", gm_prot, gm_cds

    # 4. Disrupted (putative coding disruption in continuous-contig locus)
    if gm_ex > 1:
        subcat = "Multi-exon gene model"
    elif mp_fs > 0 or mp_ist > 0 or tbl_ist == "yes" or gm_ist > 0 or (mp_start == "yes" and orf_aa < 0.85 * qlen):
        subcat = "Putative frameshift or premature stop"
    elif mp_start == "no":
        subcat = "Missing start codon"
    else:
        subcat = "Putative coding disruption"
    return "Disrupted", subcat, fb_src, fb_prot, fb_cds


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "--diagnostics",
        default="02_pre_effector_survey/data/results/2.2_pre_locus_diagnostics.tsv",
        help="Path to 2.2_pre_locus_diagnostics.tsv",
    )
    parser.add_argument(
        "--pres-fasta",
        default="02_pre_effector_survey/data/inputs/2.0_PREs.fasta",
        help="Path to 2.0_PREs.fasta",
    )
    parser.add_argument(
        "--metadata",
        default="01_genome_annotation/data/inputs/1.0_genome_metadata.tsv",
        help="Path to 1.0_genome_metadata.tsv",
    )
    parser.add_argument(
        "--out-dir",
        default="02_pre_effector_survey/data/results",
        help="Output results directory",
    )
    args = parser.parse_args()

    out_dir = Path(args.out_dir)
    out_dir.mkdir(parents=True, exist_ok=True)
    seq_root = out_dir / "sequences"
    for sub in ("intact_moryzae", "intact_all_magnaporthe", "all_detected"):
        (seq_root / sub).mkdir(parents=True, exist_ok=True)

    pre_names = [rec.id for rec in SeqIO.parse(args.pres_fasta, "fasta")]
    with open(args.metadata, encoding="utf-8") as f:
        meta_rows = list(csv.DictReader(f, delimiter="\t"))
    with open(args.diagnostics, encoding="utf-8") as f:
        diag_rows = list(csv.DictReader(f, delimiter="\t"))

    class_rows: list[dict] = []
    by_acc_pre: dict[tuple[str, str], dict] = {}
    lineage_counts: dict[tuple[str, str], Counter] = defaultdict(Counter)
    overall_counts: dict[str, Counter] = defaultdict(Counter)

    # FASTA buckets per PRE
    fastas = {
        ("intact_moryzae", "prot"): defaultdict(list),
        ("intact_moryzae", "cds"): defaultdict(list),
        ("intact_all_magnaporthe", "prot"): defaultdict(list),
        ("intact_all_magnaporthe", "cds"): defaultdict(list),
        ("all_detected", "prot"): defaultdict(list),
    }

    for row in diag_rows:
        status, subcat, seq_src, prot_seq, cds_seq = classify_row(row)
        acc = row["NCBI_Assembly_Accession"]
        iso = row["Isolate_ID"]
        clade = row["Clade_Label"]
        pre = row["PRE_Target"]

        mp_id = to_float(row["Miniprot_Identity"], 0.0) * 100.0
        tbl_pid = to_float(row["Tblastn_Pident"], 0.0)
        blp_pid = to_float(row["Geneml_Blastp_Pident"], 0.0)
        best_id = max(mp_id, tbl_pid, blp_pid)

        curated_exons = (
            row["Geneml_Exons"]
            if seq_src == "geneML"
            else (row["Miniprot_Exons"] if seq_src.startswith("miniprot") else "0")
        )
        curated_len = len(prot_seq) if prot_seq else 0
        copy_cnt = to_int(row["Ortholog_Copy_Count"], 0)
        if status.startswith("Intact") and copy_cnt == 0:
            copy_cnt = 1

        rec_out = {
            "NCBI_Assembly_Accession": acc,
            "Isolate_ID": iso,
            "Host_Lineage": row["Host_Lineage"],
            "Clade_Label": clade,
            "Organism_Name": row["Organism_Name"],
            "PRE_Target": pre,
            "Query_Length_AA": row["Query_Length_AA"],
            "Status": status,
            "Classification_Detail": subcat,
            "Sequence_Source": seq_src,
            "Ortholog_Copy_Count": copy_cnt,
            "Curated_Exons": curated_exons,
            "Curated_Protein_Len": curated_len,
            "Geneml_Exons": row["Geneml_Exons"],
            "Geneml_Score": row["Geneml_Score"],
            "Miniprot_Frameshift_Count": row["Miniprot_Frameshift_Count"],
            "Dist_To_Contig_Edge_bp": row["Dist_To_Contig_Edge_bp"],
            "Assembly_N_Count_In_CDS": row["Assembly_N_Count_In_CDS"],
            "Best_Identity_Pct": f"{best_id:.2f}",
            "Syntenic_Flanks_Count": row["Syntenic_Flanks_Count"],
            "Is_Ref_RBH": row["Is_Ref_RBH"],
            "Primary_Locus_Region": row["Primary_Locus_Region"],
            "Curated_Protein_Seq": prot_seq,
        }
        class_rows.append(rec_out)
        by_acc_pre[(acc, pre)] = rec_out
        lineage_counts[(clade, pre)][status] += 1
        overall_counts[pre][status] += 1

        gm_gene_id = row["Geneml_Gene_ID"].strip()
        seq_id = gm_gene_id if (seq_src == "geneML" and gm_gene_id) else f"{acc}_miniprot_{pre}"
        safe_clade = clade.replace(" ", "_")
        safe_status = status.replace(" ", "_").replace("(", "").replace(")", "")
        header = f"{seq_id} isolate={iso} lineage={safe_clade} status={safe_status}"

        if prot_seq:
            fastas[("all_detected", "prot")][pre].append((header, prot_seq))
        if status == "Intact" and clade not in ("M. grisea", "M. pennisetigena") and prot_seq:
            fastas[("intact_moryzae", "prot")][pre].append((header, prot_seq))
            if cds_seq:
                fastas[("intact_moryzae", "cds")][pre].append((header, cds_seq))
        if status == "Intact" and prot_seq:
            fastas[("intact_all_magnaporthe", "prot")][pre].append((header, prot_seq))
            if cds_seq:
                fastas[("intact_all_magnaporthe", "cds")][pre].append((header, cds_seq))

    # Write 2.3_pre_classification_table.tsv
    with open(out_dir / "2.3_pre_classification_table.tsv", "w", encoding="utf-8", newline="") as f:
        w = csv.DictWriter(f, fieldnames=list(class_rows[0].keys()), delimiter="\t")
        w.writeheader()
        w.writerows(class_rows)

    # Write 2.3_pre_matrix_wide.tsv (ordered by metadata)
    wide_fields = [
        "NCBI_Assembly_Accession",
        "Isolate_ID",
        "Host_Lineage",
        "Clade_Label",
        "Organism_Name",
    ] + pre_names + [f"{p}_Copy" for p in pre_names]
    with open(out_dir / "2.3_pre_matrix_wide.tsv", "w", encoding="utf-8", newline="") as f:
        w = csv.DictWriter(f, fieldnames=wide_fields, delimiter="\t")
        w.writeheader()
        for m in meta_rows:
            acc = m["NCBI_Assembly_Accession"]
            row_w = {
                "NCBI_Assembly_Accession": acc,
                "Isolate_ID": m["Isolate_ID"],
                "Host_Lineage": m["Host_Lineage"],
                "Clade_Label": m["Clade_Label"],
                "Organism_Name": m["Organism_Name"],
            }
            for p in pre_names:
                c = by_acc_pre[(acc, p)]
                row_w[p] = c["Status"]
                row_w[f"{p}_Copy"] = c["Ortholog_Copy_Count"]
            w.writerow(row_w)

    # Write 2.3_pre_summary_by_lineage.tsv
    clade_order = []
    for m in meta_rows:
        if m["Clade_Label"] not in clade_order:
            clade_order.append(m["Clade_Label"])
    clade_n = Counter(m["Clade_Label"] for m in meta_rows)

    with open(out_dir / "2.3_pre_summary_by_lineage.tsv", "w", encoding="utf-8", newline="") as f:
        fields = ["Clade_Label", "Genomes_N", "PRE_Target"] + STATUS_ORDER
        w = csv.DictWriter(f, fieldnames=fields, delimiter="\t")
        w.writeheader()
        for p in pre_names:
            row_tot = {"Clade_Label": "ALL_106", "Genomes_N": len(meta_rows), "PRE_Target": p}
            for st in STATUS_ORDER:
                row_tot[st] = overall_counts[p].get(st, 0)
            w.writerow(row_tot)
        for clade in clade_order:
            for p in pre_names:
                row_c = {"Clade_Label": clade, "Genomes_N": clade_n[clade], "PRE_Target": p}
                for st in STATUS_ORDER:
                    row_c[st] = lineage_counts[(clade, p)].get(st, 0)
                w.writerow(row_c)

    # Write FASTA files sorted by Clade_Label, Isolate_ID
    for (subset, mol), by_pre in fastas.items():
        suffix = "protein.fasta" if mol == "prot" else "cds.fasta"
        for pre in pre_names:
            recs = by_pre.get(pre, [])
            fpath = seq_root / subset / f"{pre}_{suffix}"
            with open(fpath, "w", encoding="utf-8") as f:
                for hdr, seq in recs:
                    f.write(f">{hdr}\n{seq}\n")

    print("Classification & FASTA export summary (across 106 genomes):")
    for p in pre_names:
        c = overall_counts[p]
        print(f"  {p}: " + ", ".join(f"{st}={c.get(st, 0)}" for st in STATUS_ORDER))


if __name__ == "__main__":
    main()
