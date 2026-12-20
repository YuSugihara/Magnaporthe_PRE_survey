#!/usr/bin/env python3
"""Step 2.4: Align intact PRE protein families (MAFFT L-INS-i) and summarize sequence
conservation + Pmk1 MAPK proline-directed (S/T-P) motif conservation.
"""

from __future__ import annotations

import argparse
import csv
import statistics
import subprocess
from pathlib import Path

from Bio import SeqIO


def parse_meta(desc: str) -> dict[str, str]:
    """Parse key=value tokens from FASTA description fields."""
    meta = {}
    for tok in desc.split()[1:]:
        if "=" in tok:
            k, v = tok.split("=", 1)
            meta[k] = v
    return meta


def resolve_bin(bin_dir: str, tool: str) -> str:
    if bin_dir:
        cand = Path(bin_dir) / tool
        if cand.exists():
            return str(cand)
    return tool


def pairwise_identity(a: str, b: str) -> float:
    aligned = sum(1 for x, y in zip(a, b) if x != "-" or y != "-")
    if aligned == 0:
        return 0.0
    ident = sum(1 for x, y in zip(a, b) if x == y and x != "-")
    return 100.0 * ident / aligned


def find_sp_tp_sites(seq: str) -> list[tuple[int, str]]:
    """Return 1-based positions and motif ('SP' or 'TP') in ungapped sequence."""
    sites = []
    for i in range(len(seq) - 1):
        if seq[i] in ("S", "T") and seq[i + 1] == "P":
            sites.append((i + 1, seq[i : i + 2]))
    return sites


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "--results-dir",
        default="02_pre_effector_survey/data/results",
        help="Step 2.3 results directory containing sequences/",
    )
    parser.add_argument("--ref-isolate", default="Guy11", help="Reference isolate ID in FASTA description (isolate=...)")
    parser.add_argument("--threads", type=int, default=8, help="MAFFT threads")
    parser.add_argument("--bin-dir", default="", help="Directory containing mafft")
    args = parser.parse_args()

    res_dir = Path(args.results_dir)
    seq_root = res_dir / "sequences"
    aln_root = res_dir / "alignments"
    for d in (aln_root / "intact_moryzae", aln_root / "intact_all_magnaporthe"):
        d.mkdir(parents=True, exist_ok=True)

    mafft_bin = resolve_bin(args.bin_dir, "mafft")
    pres = [f"PRE{i}" for i in range(1, 8)]

    # 1. Align with MAFFT L-INS-i
    for subset in ("intact_moryzae", "intact_all_magnaporthe"):
        for pre in pres:
            in_fa = seq_root / subset / f"{pre}_protein.fasta"
            if not in_fa.exists():
                continue
            aln_fa = aln_root / subset / f"{pre}_protein_aligned.fasta"
            res = subprocess.run(
                [mafft_bin, "--localpair", "--maxiterate", "1000", "--thread", str(args.threads), str(in_fa)],
                check=True,
                capture_output=True,
                text=True,
            )
            aln_fa.write_text(res.stdout, encoding="utf-8")

    # 2. Compute conservation & S/T-P phosphosite motif metrics
    summary_rows = []
    for pre in pres:
        mo_aln = aln_root / "intact_moryzae" / f"{pre}_protein_aligned.fasta"
        all_aln = aln_root / "intact_all_magnaporthe" / f"{pre}_protein_aligned.fasta"
        mo_recs = list(SeqIO.parse(str(mo_aln), "fasta"))
        all_recs = list(SeqIO.parse(str(all_aln), "fasta"))

        ref_rec = next(r for r in mo_recs if parse_meta(r.description).get("isolate") == args.ref_isolate)
        ref_aligned = str(ref_rec.seq)
        ref_ungapped = ref_aligned.replace("-", "")

        # Map 1-based ungapped positions in ref -> alignment column indices
        ref_pos_to_col = {}
        u = 0
        for col_i, ch in enumerate(ref_aligned):
            if ch != "-":
                u += 1
                ref_pos_to_col[u] = col_i

        # Pairwise identities vs reference in M. oryzae and in outgroups
        mo_ids = [pairwise_identity(ref_aligned, str(r.seq)) for r in mo_recs]
        out_recs = [r for r in all_recs if parse_meta(r.description).get("lineage") in ("M._grisea", "M._pennisetigena")]
        all_ref = next(r for r in all_recs if parse_meta(r.description).get("isolate") == args.ref_isolate)
        out_ids = [pairwise_identity(str(all_ref.seq), str(r.seq)) for r in out_recs]

        mo_lens = [len(str(r.seq).replace("-", "")) for r in mo_recs]
        all_lens = [len(str(r.seq).replace("-", "")) for r in all_recs]

        # Check Guy11 S/T-P motifs across intact_moryzae
        sp_tp_sites = find_sp_tp_sites(ref_ungapped)
        conserved_95 = []
        variable_sites = []
        for pos, motif in sp_tp_sites:
            c1 = ref_pos_to_col[pos]
            c2 = ref_pos_to_col[pos + 1]
            match_mo = sum(
                1 for r in mo_recs if str(r.seq)[c1] == motif[0] and str(r.seq)[c2] == "P"
            )
            frac = match_mo / len(mo_recs)
            label = f"{motif[0]}{pos}P({100*frac:.0f}%)"
            if frac >= 0.95:
                conserved_95.append(label)
            else:
                variable_sites.append(label)

        summary_rows.append(
            {
                "PRE_Target": pre,
                "Intact_Moryzae_N": len(mo_recs),
                "Intact_All_N": len(all_recs),
                "Moryzae_Aln_Len": len(ref_aligned),
                "All_Aln_Len": len(str(all_ref.seq)),
                "Moryzae_Len_Range_AA": f"{min(mo_lens)}-{max(mo_lens)}" if min(mo_lens) != max(mo_lens) else str(mo_lens[0]),
                "All_Len_Range_AA": f"{min(all_lens)}-{max(all_lens)}" if min(all_lens) != max(all_lens) else str(all_lens[0]),
                "Moryzae_Median_Id_vs_Ref_Pct": f"{statistics.median(mo_ids):.2f}",
                "Moryzae_Min_Id_vs_Ref_Pct": f"{min(mo_ids):.2f}",
                "Outgroup_Id_Range_vs_Ref_Pct": f"{min(out_ids):.2f}-{max(out_ids):.2f}" if out_ids else "NA",
                "Ref_SP_TP_Count": len(sp_tp_sites),
                "Ref_SP_TP_Conserved_95pct_Count": len(conserved_95),
                "Ref_SP_TP_Conserved_Details": "; ".join(conserved_95) if conserved_95 else "none",
                "Ref_SP_TP_Variable_Details": "; ".join(variable_sites) if variable_sites else "none",
            }
        )
        print(
            f"{pre}: M.oryzae n={len(mo_recs)} (len {min(mo_lens)}-{max(mo_lens)} aa, min_id={min(mo_ids):.1f}%), "
            f"All n={len(all_recs)}, Guy11 S/T-P={len(conserved_95)}/{len(sp_tp_sites)} >=95% conserved"
        )

    out_tsv = res_dir / "2.4_pre_alignment_conservation.tsv"
    with open(out_tsv, "w", encoding="utf-8", newline="") as f:
        w = csv.DictWriter(f, fieldnames=list(summary_rows[0].keys()), delimiter="\t")
        w.writeheader()
        w.writerows(summary_rows)
    print(f"Wrote {out_tsv}")


if __name__ == "__main__":
    main()
