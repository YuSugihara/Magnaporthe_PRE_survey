#!/usr/bin/env python3
"""Step 2.2: Extract PRE1-PRE7 locus diagnostics from miniprot, tblastn, blastp, and geneML.

Combines:
  1. miniprot spliced alignments (all hits, PAF identity/coverage, frameshifts, stops)
  2. tblastn translated genome hits (clustered per locus)
  3. geneML gene predictions (strictly same-locus overlap + blastp + splice sites + score)
  4. Batched Reciprocal Best Hit (RBH) and +/-5-gene microsynteny vs reference proteome
  5. Direct genomic DNA checks (contig edge distance, assembly Ns strictly in CDS vs flank,
     longest intact single-exon ORF, locus span mod 3)

Outputs:
  - 2.2_pre_all_hits.tsv          (every distinct genomic locus across all search methods)
  - 2.2_pre_locus_diagnostics.tsv (742 rows = 106 genomes x 7 PREs, sorted deterministically)
"""

from __future__ import annotations

import argparse
import csv
import gzip
import re
import subprocess
import tempfile
from collections import Counter, defaultdict
from pathlib import Path

from Bio import SeqIO
from Bio.Seq import Seq


def revcomp(seq: str) -> str:
    return str(Seq(seq).reverse_complement())


def resolve_bin(bin_dir: str, tool: str) -> str:
    if bin_dir:
        candidate = Path(bin_dir) / tool
        if candidate.exists():
            return str(candidate)
    return tool


def parse_pres_fasta(path: Path) -> dict[str, str]:
    return {rec.id: str(rec.seq).upper() for rec in SeqIO.parse(str(path), "fasta")}


def parse_fasta_dict(path: Path) -> dict[str, str]:
    if not path.exists():
        return {}
    return {rec.id: str(rec.seq) for rec in SeqIO.parse(str(path), "fasta")}


def parse_fasta_gz_dict(path: Path) -> dict[str, str]:
    if not path.exists():
        return {}
    with gzip.open(path, "rt", encoding="utf-8") as handle:
        return {rec.id: str(rec.seq) for rec in SeqIO.parse(handle, "fasta")}


def parse_miniprot_gff(
    gff_path: Path, cds_seqs: dict[str, str], prot_seqs: dict[str, str]
) -> dict[str, list[dict]]:
    """Parse all miniprot hits per PRE, attaching preceding ##PAF metrics."""
    hits_by_pre: dict[str, list[dict]] = defaultdict(list)
    if not gff_path.exists():
        return hits_by_pre

    last_paf_by_pre: dict[str, dict] = {}
    mrna_records: dict[str, dict] = {}
    cds_coords: dict[str, list[tuple[int, int]]] = defaultdict(list)

    with open(gff_path, encoding="utf-8") as f:
        for raw in f:
            line = raw.rstrip("\n")
            if line.startswith("##PAF\t"):
                cols = line.split("\t")[1:]
                if len(cols) >= 11:
                    qname = cols[0]
                    qlen = int(cols[1])
                    qstart = int(cols[2])
                    qend = int(cols[3])
                    strand = cols[4]
                    tname = cols[5]
                    tstart = int(cols[7]) + 1
                    tend = int(cols[8])
                    matches = int(cols[9])
                    aln_len = int(cols[10])
                    paf_score = 0
                    for tag in cols[11:]:
                        if tag.startswith("ms:i:"):
                            paf_score = int(tag[5:])
                    last_paf_by_pre[qname] = {
                        "qlen": qlen,
                        "qcov": (qend - qstart) / qlen if qlen else 0.0,
                        "paf_identity": matches / aln_len if aln_len else 0.0,
                        "paf_score": paf_score,
                        "paf_coords": (tname, tstart, tend, strand),
                    }
                continue
            if line.startswith("#") or not line.strip():
                continue
            cols = line.split("\t")
            if len(cols) < 9:
                continue
            ftype = cols[2]
            attrs = dict(kv.split("=", 1) for kv in cols[8].split(";") if "=" in kv)
            if ftype == "mRNA":
                mid = attrs.get("ID", "")
                target = attrs.get("Target", "")
                pre = target.split()[0] if target else ""
                if not mid or not pre:
                    continue
                fs_attr = int(attrs.get("Frameshift", "0"))
                rank = int(attrs.get("Rank", "1"))
                ident = float(attrs.get("Identity", "0.0"))
                pos_sim = float(attrs.get("Positive", "0.0"))
                paf = last_paf_by_pre.get(pre, {})
                mrna_records[mid] = {
                    "pre": pre,
                    "mrna_id": mid,
                    "contig": cols[0],
                    "start": int(cols[3]),
                    "end": int(cols[4]),
                    "strand": cols[6],
                    "rank": rank,
                    "identity": ident,
                    "positive": pos_sim,
                    "qcov": paf.get("qcov", 0.0),
                    "paf_score": paf.get("paf_score", 0),
                    "frameshift_count": fs_attr,
                    "stop_codon_attr": False,
                }
            elif ftype == "CDS":
                pid = attrs.get("Parent", "")
                if pid in mrna_records:
                    cds_coords[pid].append((int(cols[3]), int(cols[4])))
                    if "Frameshift" in attrs:
                        mrna_records[pid]["frameshift_count"] = max(
                            mrna_records[pid]["frameshift_count"], int(attrs["Frameshift"])
                        )
            elif ftype == "stop_codon":
                pid = attrs.get("Parent", "")
                if pid in mrna_records:
                    mrna_records[pid]["stop_codon_attr"] = True

    for mid, rec in mrna_records.items():
        exons = sorted(cds_coords.get(mid, []))
        rec["exons"] = len(exons)
        if exons:
            rec["start"] = min(s for s, _ in exons)
            rec["end"] = max(e for _, e in exons)
        cds_seq = cds_seqs.get(mid, "").upper()
        prot_seq = prot_seqs.get(mid, "").upper()
        if not prot_seq and cds_seq:
            trim_len = len(cds_seq) - (len(cds_seq) % 3)
            prot_seq = str(Seq(cds_seq[:trim_len]).translate(to_stop=False))
        prot_clean = prot_seq.rstrip("*.")
        rec["cds_seq"] = cds_seq
        rec["prot_seq"] = prot_seq
        rec["prot_len"] = len(prot_clean)
        rec["has_start"] = prot_clean.startswith("M")
        rec["has_stop"] = prot_seq.endswith("*") or rec["stop_codon_attr"]
        rec["internal_stops"] = prot_clean.count("*") + prot_clean.count(".")
        rec["region_str"] = (
            f"{rec['contig']}:{rec['start']}-{rec['end']}({rec['strand']})[{rec['exons']}]"
        )
        hits_by_pre[rec["pre"]].append(rec)

    for pre in hits_by_pre:
        hits_by_pre[pre].sort(key=lambda r: (r["rank"], -r["paf_score"], -r["identity"]))
    return hits_by_pre


def merge_intervals(intervals: list[tuple[int, int]]) -> int:
    if not intervals:
        return 0
    ivs = sorted(intervals)
    cur_s, cur_e = ivs[0]
    total = 0
    for s, e in ivs[1:]:
        if s <= cur_e + 1:
            cur_e = max(cur_e, e)
        else:
            total += cur_e - cur_s + 1
            cur_s, cur_e = s, e
    total += cur_e - cur_s + 1
    return total


def parse_tblastn_loci(tbl_path: Path, qlen_map: dict[str, int]) -> dict[str, list[dict]]:
    """Cluster tblastn HSPs per PRE into genomic loci (same contig/strand, gap <= 3000 bp)."""
    hsps_by_key: dict[tuple[str, str, str], list[dict]] = defaultdict(list)
    if not tbl_path.exists():
        return {}
    with open(tbl_path, encoding="utf-8") as f:
        for line in f:
            if not line.strip() or line.startswith("#"):
                continue
            cols = line.rstrip("\n").split("\t")
            if len(cols) < 16:
                continue
            pre = cols[0]
            sseqid = cols[1]
            pident = float(cols[2])
            length = int(cols[3])
            qstart, qend = int(cols[6]), int(cols[7])
            s1, s2 = int(cols[8]), int(cols[9])
            evalue = float(cols[10])
            bitscore = float(cols[11])
            qlen = int(cols[12])
            sframe = int(cols[14])
            sseq = cols[15]
            strand = "+" if sframe > 0 else "-"
            sstart, send = min(s1, s2), max(s1, s2)
            hsps_by_key[(pre, sseqid, strand)].append(
                {
                    "contig": sseqid,
                    "strand": strand,
                    "sstart": sstart,
                    "send": send,
                    "qstart": min(qstart, qend),
                    "qend": max(qstart, qend),
                    "pident": pident,
                    "length": length,
                    "evalue": evalue,
                    "bitscore": bitscore,
                    "qlen": qlen,
                    "has_internal_stop": "*" in sseq.rstrip("*"),
                }
            )

    loci_by_pre: dict[str, list[dict]] = defaultdict(list)
    for (pre, contig, strand), hsps in hsps_by_key.items():
        hsps.sort(key=lambda h: h["sstart"])
        clusters: list[list[dict]] = []
        for h in hsps:
            if clusters and h["sstart"] <= max(x["send"] for x in clusters[-1]) + 3000:
                clusters[-1].append(h)
            else:
                clusters.append([h])
        qlen = qlen_map.get(pre, hsps[0]["qlen"])
        for cl in clusters:
            l_start = min(h["sstart"] for h in cl)
            l_end = max(h["send"] for h in cl)
            q_cov_aa = merge_intervals([(h["qstart"], h["qend"]) for h in cl])
            best_h = max(cl, key=lambda h: h["bitscore"])
            tot_bits = sum(h["bitscore"] for h in cl)
            weighted_pid = (
                sum(h["pident"] * h["length"] for h in cl) / sum(h["length"] for h in cl)
            )
            loci_by_pre[pre].append(
                {
                    "pre": pre,
                    "contig": contig,
                    "start": l_start,
                    "end": l_end,
                    "strand": strand,
                    "pident": weighted_pid,
                    "qcov": q_cov_aa / qlen if qlen else 0.0,
                    "evalue": min(h["evalue"] for h in cl),
                    "bitscore": best_h["bitscore"],
                    "sum_bitscore": tot_bits,
                    "hsp_count": len(cl),
                    "has_internal_stop": any(h["has_internal_stop"] for h in cl),
                    "region_str": f"{contig}:{l_start}-{l_end}({strand})[{len(cl)}HSP]",
                }
            )
    for pre in loci_by_pre:
        loci_by_pre[pre].sort(key=lambda x: (-x["sum_bitscore"], x["evalue"]))
    return loci_by_pre


def parse_blastp_hits(blp_path: Path) -> dict[str, dict[str, dict]]:
    """Return {pre: {geneml_mrna_id: best_blastp_dict}}."""
    res: dict[str, dict[str, dict]] = defaultdict(dict)
    if not blp_path.exists():
        return res
    with open(blp_path, encoding="utf-8") as f:
        for line in f:
            if not line.strip() or line.startswith("#"):
                continue
            cols = line.rstrip("\n").split("\t")
            if len(cols) < 14:
                continue
            pre, sseqid = cols[0], cols[1]
            pident = float(cols[2])
            qstart, qend = int(cols[6]), int(cols[7])
            sstart, send = int(cols[8]), int(cols[9])
            evalue = float(cols[10])
            bitscore = float(cols[11])
            qlen, slen = int(cols[12]), int(cols[13])
            qcov = (abs(qend - qstart) + 1) / qlen if qlen else 0.0
            scov = (abs(send - sstart) + 1) / slen if slen else 0.0
            prev = res[pre].get(sseqid)
            if prev is None or bitscore > prev["bitscore"]:
                res[pre][sseqid] = {
                    "pident": pident,
                    "qcov": qcov,
                    "scov": scov,
                    "evalue": evalue,
                    "bitscore": bitscore,
                }
    return res


def parse_geneml_gff(
    gff_gz: Path,
) -> tuple[dict[str, dict], dict[tuple[str, str], list[dict]], dict[str, list[dict]]]:
    """Parse geneML GFF3.gz into {mrna_id}, {(contig, strand)}, and sorted {contig}."""
    mrnas: dict[str, dict] = {}
    cds_coords: dict[str, list[tuple[int, int]]] = defaultdict(list)
    by_cs: dict[tuple[str, str], list[dict]] = defaultdict(list)
    by_contig: dict[str, list[dict]] = defaultdict(list)

    with gzip.open(gff_gz, "rt", encoding="utf-8") as f:
        for line in f:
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
                    mrnas[mid] = {
                        "mrna_id": mid,
                        "gene_id": attrs.get("Parent", mid),
                        "contig": cols[0],
                        "start": int(cols[3]),
                        "end": int(cols[4]),
                        "strand": cols[6],
                        "score": cols[5],
                    }
            elif ftype == "CDS":
                pid = attrs.get("Parent", "")
                if pid:
                    cds_coords[pid].append((int(cols[3]), int(cols[4])))
    for mid, rec in mrnas.items():
        exons = sorted(cds_coords.get(mid, []))
        rec["exon_coords"] = exons
        rec["exons"] = len(exons)
        if exons:
            rec["cds_start"] = exons[0][0]
            rec["cds_end"] = exons[-1][1]
        else:
            rec["cds_start"] = rec["start"]
            rec["cds_end"] = rec["end"]
        rec["region_str"] = (
            f"{rec['contig']}:{rec['cds_start']}-{rec['cds_end']}({rec['strand']})[{rec['exons']}]"
        )
        by_cs[(rec["contig"], rec["strand"])].append(rec)
        by_contig[rec["contig"]].append(rec)

    for ctg, lst in by_contig.items():
        lst.sort(key=lambda g: (g["cds_start"], g["cds_end"]))
        for i, rec in enumerate(lst):
            rec["contig_idx"] = i
    return mrnas, by_cs, by_contig


def longest_overlapping_1exon_orf(
    contig_seq: str, locus_start: int, locus_end: int, strand: str
) -> int:
    """Find longest unbroken same-strand ORF (ATG-to-stop or edge-bounded) overlapping core."""
    clen = len(contig_seq)
    win_start = max(1, locus_start - 1500)
    win_end = min(clen, locus_end + 1500)
    sub = contig_seq[win_start - 1 : win_end].upper()
    if strand == "+":
        dna = sub
        core_rel_s = locus_start - win_start
        core_rel_e = locus_end - win_start
    else:
        dna = revcomp(sub)
        core_rel_s = win_end - locus_end
        core_rel_e = win_end - locus_start

    best_aa = 0
    for frame in range(3):
        nt = dna[frame:]
        n_cod = len(nt) // 3
        aa_str = str(Seq(nt[: n_cod * 3]).translate(to_stop=False))
        pos = 0
        for block in aa_str.split("*"):
            blk_len = len(block)
            blk_nt_s = frame + pos * 3
            blk_nt_e = frame + (pos + blk_len) * 3
            if blk_nt_e > core_rel_s and blk_nt_s < core_rel_e:
                at_5p_edge = (win_start == 1 and strand == "+") or (win_end == clen and strand == "-")
                if "M" in block:
                    m_idx = block.index("M")
                    orf_nt_s = frame + (pos + m_idx) * 3
                    if blk_nt_e > core_rel_s and orf_nt_s < core_rel_e:
                        best_aa = max(best_aa, blk_len - m_idx)
                elif pos == 0 and at_5p_edge:
                    best_aa = max(best_aa, blk_len)
            pos += blk_len + 1
    return best_aa


def check_canonical_splice_sites(contig_seq: str, exon_coords: list[tuple[int, int]], strand: str) -> str:
    """For multi-exon geneML models, inspect intron donor/acceptor dinucleotides."""
    if len(exon_coords) <= 1:
        return "NA"
    exons = sorted(exon_coords)
    sites = []
    for i in range(len(exons) - 1):
        intron_s = exons[i][1] + 1
        intron_e = exons[i + 1][0] - 1
        if intron_e - intron_s + 1 < 4:
            sites.append("SHORT")
            continue
        intron_seq = contig_seq[intron_s - 1 : intron_e].upper()
        if strand == "-":
            intron_seq = revcomp(intron_seq)
        sites.append(f"{intron_seq[:2]}-{intron_seq[-2:]}")
    all_canon = all(s in ("GT-AG", "GC-AG") for s in sites)
    return ("yes:" if all_canon else "no:") + ",".join(sites)


def intervals_overlap(a_s: int, a_e: int, b_s: int, b_e: int, pad: int = 0) -> bool:
    return not (a_e + pad < b_s or b_e + pad < a_s)


def cluster_all_loci(
    mp_hits: list[dict],
    tbl_loci: list[dict],
    blp_hits: dict[str, dict],
    gm_mrnas: dict[str, dict],
    gm_by_cs: dict[tuple[str, str], list[dict]],
) -> list[dict]:
    """Cluster miniprot, tblastn, and blastp hits into distinct genomic loci with best local geneML."""
    loci: list[dict] = []

    def find_or_create(contig: str, start: int, end: int, strand: str) -> dict:
        for loc in loci:
            if (
                loc["contig"] == contig
                and loc["strand"] == strand
                and intervals_overlap(loc["start"], loc["end"], start, end, pad=500)
            ):
                loc["start"] = min(loc["start"], start)
                loc["end"] = max(loc["end"], end)
                return loc
        new_loc = {
            "contig": contig,
            "start": start,
            "end": end,
            "strand": strand,
            "mp_list": [],
            "tbl_list": [],
            "blp_list": [],
            "best_mp": None,
            "best_tbl": None,
            "ov_gms": [],
            "best_gm": None,
            "blp_info": {},
            "is_ref_rbh": "NA",
            "syntenic_flanks": "NA",
        }
        loci.append(new_loc)
        return new_loc

    for h in mp_hits:
        loc = find_or_create(h["contig"], h["start"], h["end"], h["strand"])
        loc["mp_list"].append(h)
    for t in tbl_loci:
        loc = find_or_create(t["contig"], t["start"], t["end"], t["strand"])
        loc["tbl_list"].append(t)
    for mid, b in blp_hits.items():
        gm = gm_mrnas.get(mid)
        if gm:
            loc = find_or_create(gm["contig"], gm["cds_start"], gm["cds_end"], gm["strand"])
            loc["blp_list"].append((mid, b))

    for loc in loci:
        loc["mp_list"].sort(key=lambda m: (m["rank"], -m["paf_score"], -m["identity"]))
        loc["tbl_list"].sort(key=lambda t: (-t["sum_bitscore"], t["evalue"]))
        loc["best_mp"] = loc["mp_list"][0] if loc["mp_list"] else None
        loc["best_tbl"] = loc["tbl_list"][0] if loc["tbl_list"] else None

        ov_gms = [
            g
            for g in gm_by_cs.get((loc["contig"], loc["strand"]), [])
            if intervals_overlap(g["cds_start"], g["cds_end"], loc["start"], loc["end"])
        ]
        ov_gms.sort(
            key=lambda g: (
                -(blp_hits.get(g["mrna_id"], {}).get("bitscore", 0.0)),
                -(min(g["cds_end"], loc["end"]) - max(g["cds_start"], loc["start"])),
            )
        )
        loc["ov_gms"] = ov_gms
        loc["best_gm"] = ov_gms[0] if ov_gms else None
        if loc["best_gm"]:
            loc["blp_info"] = blp_hits.get(loc["best_gm"]["mrna_id"], {})

        mp_id = loc["best_mp"]["identity"] * 100.0 if loc["best_mp"] else 0.0
        mp_qcov = loc["best_mp"]["qcov"] if loc["best_mp"] else 0.0
        paf_sc = loc["best_mp"]["paf_score"] if loc["best_mp"] else 0
        tbl_pid = loc["best_tbl"]["pident"] if loc["best_tbl"] else 0.0
        tbl_bits = loc["best_tbl"]["sum_bitscore"] if loc["best_tbl"] else 0.0
        blp_pid = loc["blp_info"].get("pident", 0.0)
        blp_bits = loc["blp_info"].get("bitscore", 0.0)

        loc["max_id"] = max(mp_id, tbl_pid, blp_pid)
        loc["best_bits"] = max(tbl_bits, blp_bits, float(paf_sc))
        loc["mp_id_pct"] = mp_id
        loc["mp_qcov"] = mp_qcov
        loc["tbl_bits"] = tbl_bits
        loc["blp_bits"] = blp_bits
        loc["paf_score"] = paf_sc
        loc["best_mp_rank"] = loc["best_mp"]["rank"] if loc["best_mp"] else 999

    return loci


def locus_sort_key(loc: dict) -> tuple:
    """Orthology-aware ranking across high-identity, syntenic/RBH divergent, and other loci."""
    max_id = loc["max_id"]
    best_mp = loc["best_mp"]
    best_tbl = loc["best_tbl"]
    blp = loc["blp_info"]

    tbl_bits = loc["tbl_bits"]
    blp_bits = loc["blp_bits"]
    paf_sc = loc["paf_score"]
    mp_qcov = loc["mp_qcov"]
    mp_id = loc["mp_id_pct"]
    best_bits = max(tbl_bits, blp_bits)

    is_tier0 = max_id >= 70.0 and (tbl_bits >= 80.0 or blp_bits >= 80.0 or mp_qcov >= 0.45)
    if is_tier0:
        return (0, -best_bits, -paf_sc, loc["best_mp_rank"], loc["contig"], loc["start"])

    syn = loc["syntenic_flanks"] if isinstance(loc["syntenic_flanks"], int) else 0
    is_rbh = loc["is_ref_rbh"] == "yes"
    has_sig_ev = (
        (best_tbl is not None and best_tbl["evalue"] <= 1e-5)
        or (bool(blp) and blp["evalue"] <= 1e-5)
        or (best_mp is not None and best_mp["identity"] >= 0.35 and best_mp["qcov"] >= 0.40)
        or (syn >= 3 and is_rbh and bool(blp) and blp["evalue"] <= 1e-2)
    )
    is_tier1 = (syn >= 1 or is_rbh) and has_sig_ev
    if is_tier1:
        return (
            1,
            -(1 if syn >= 2 else 0),
            -syn,
            -round(mp_id, 2),
            -(1 if is_rbh else 0),
            -best_bits,
            -paf_sc,
            loc["best_mp_rank"],
        )

    return (2, -round(mp_id, 2), -best_bits, -paf_sc, loc["best_mp_rank"], loc["contig"], loc["start"])


def compute_ortholog_copy_count(loci: list[dict]) -> int:
    """Count distinct high-identity full/near-full orthologous loci (>=70% id, >=80% qcov)."""
    cnt = 0
    for loc in loci:
        mp = loc["best_mp"]
        tbl = loc["best_tbl"]
        blp = loc["blp_info"]
        max_id = loc["max_id"]
        max_qcov = max(
            mp["qcov"] if mp else 0.0,
            tbl["qcov"] if tbl else 0.0,
            blp.get("qcov", 0.0),
        )
        if max_id >= 70.0 and max_qcov >= 0.80:
            cnt += 1
    return cnt


def run_batched_orthology_check(
    meta_rows: list[dict],
    per_genome_data: list[dict],
    pre_names: list[str],
    geneml_dir: Path,
    ref_accession: str,
    bin_dir: str,
    threads: int = 8,
) -> None:
    """Run one batched BLASTP pass vs reference proteome for best-hit + +/-5 flanking synteny."""
    ref_row = next((m for m in meta_rows if m["NCBI_Assembly_Accession"] == ref_accession), None)
    if ref_row is None:
        raise ValueError(f"Reference accession {ref_accession!r} not found in metadata")

    ref_prefix = ref_row["Genome_Prefix"]
    ref_prot_seqs = parse_fasta_gz_dict(geneml_dir / "protein" / f"{ref_prefix}_geneml_protein.fasta.gz")
    ref_mrnas, _, ref_by_contig = parse_geneml_gff(geneml_dir / "gff" / f"{ref_prefix}_geneml.gff3.gz")
    ref_pos = {mid: (rec["contig"], rec["contig_idx"]) for mid, rec in ref_mrnas.items()}

    # Identify reference geneML ID for each PRE1..PRE7 from the reference genome's Tier 0 loci
    ref_gdata = next(g for g in per_genome_data if g["acc"] == ref_accession)
    ref_pre_gene: dict[str, str] = {}
    for pre in pre_names:
        loci = ref_gdata["loci_by_pre"][pre]
        if loci and loci[0]["best_gm"]:
            ref_pre_gene[pre] = loci[0]["best_gm"]["mrna_id"]

    # Collect proteins needing evaluation: divergent (max_id < 70) or multi-locus (len(loci) > 1)
    query_seqs: dict[str, str] = {}
    eval_requests: list[tuple[dict, str, str | None, list[str]]] = []

    for gdata in per_genome_data:
        acc = gdata["acc"]
        prefix = gdata["prefix"]
        loci_by_pre = gdata["loci_by_pre"]
        need_prot = False
        for pre in pre_names:
            loci = loci_by_pre[pre]
            if len(loci) > 1 or any(loc["max_id"] < 70.0 for loc in loci):
                need_prot = True
                break
        if not need_prot:
            continue

        prot_seqs = parse_fasta_gz_dict(geneml_dir / "protein" / f"{prefix}_geneml_protein.fasta.gz")
        by_contig = gdata["gm_by_contig"]

        for pre in pre_names:
            loci = loci_by_pre[pre]
            if not loci:
                continue
            do_check = len(loci) > 1 or any(loc["max_id"] < 70.0 for loc in loci)
            if not do_check:
                continue
            for loc in loci:
                best_gm = loc["best_gm"]
                cand_id = best_gm["mrna_id"] if best_gm else None
                ctg_genes = by_contig.get(loc["contig"], [])
                center_idx = best_gm["contig_idx"] if best_gm else None
                if center_idx is None and ctg_genes:
                    lmid = 0.5 * (loc["start"] + loc["end"])
                    center_idx = min(
                        range(len(ctg_genes)),
                        key=lambda i: abs(0.5 * (ctg_genes[i]["cds_start"] + ctg_genes[i]["cds_end"]) - lmid),
                    )
                flank_ids: list[str] = []
                if center_idx is not None:
                    for j in range(max(0, center_idx - 5), min(len(ctg_genes), center_idx + 6)):
                        fid = ctg_genes[j]["mrna_id"]
                        if cand_id and fid == cand_id:
                            continue
                        flank_ids.append(fid)
                        if fid in prot_seqs:
                            query_seqs[f"{acc}::{fid}"] = prot_seqs[fid].rstrip("*")
                if cand_id and cand_id in prot_seqs:
                    query_seqs[f"{acc}::{cand_id}"] = prot_seqs[cand_id].rstrip("*")
                eval_requests.append((loc, pre, f"{acc}::{cand_id}" if cand_id else None, [f"{acc}::{fid}" for fid in flank_ids]))

    if not query_seqs:
        return

    with tempfile.TemporaryDirectory() as td:
        td_path = Path(td)
        db_fa = td_path / "ref_proteome.fa"
        q_fa = td_path / "queries.fa"
        db_prefix = td_path / "ref_db"
        with open(db_fa, "w", encoding="utf-8") as f:
            for k, v in ref_prot_seqs.items():
                f.write(f">{k}\n{v}\n")
        with open(q_fa, "w", encoding="utf-8") as f:
            for k, v in query_seqs.items():
                f.write(f">{k}\n{v}\n")

        subprocess.run(
            [resolve_bin(bin_dir, "makeblastdb"), "-in", str(db_fa), "-dbtype", "prot", "-out", str(db_prefix)],
            check=True,
            stdout=subprocess.DEVNULL,
            stderr=subprocess.DEVNULL,
        )
        res = subprocess.run(
            [
                resolve_bin(bin_dir, "blastp"),
                "-query",
                str(q_fa),
                "-db",
                str(db_prefix),
                "-seg",
                "no",
                "-evalue",
                "1e-2",
                "-max_target_seqs",
                "1",
                "-num_threads",
                str(threads),
                "-outfmt",
                "6 qseqid sseqid evalue bitscore",
            ],
            check=True,
            capture_output=True,
            text=True,
        )

    top_ref_hit: dict[str, tuple[str, float, float]] = {}
    for line in res.stdout.strip().splitlines():
        cols = line.split("\t")
        if len(cols) < 4:
            continue
        qid, sid, ev, bits = cols[0], cols[1], float(cols[2]), float(cols[3])
        if qid not in top_ref_hit or bits > top_ref_hit[qid][2]:
            top_ref_hit[qid] = (sid, ev, bits)

    for loc, pre, cand_key, flank_keys in eval_requests:
        target_ref_id = ref_pre_gene.get(pre)
        if cand_key and target_ref_id:
            hit = top_ref_hit.get(cand_key)
            loc["is_ref_rbh"] = "yes" if (hit and hit[0] == target_ref_id) else "no"
        else:
            loc["is_ref_rbh"] = "no"

        syn_cnt = 0
        if target_ref_id and target_ref_id in ref_pos:
            ref_ctg, ref_idx = ref_pos[target_ref_id]
            for fkey in flank_keys:
                hit = top_ref_hit.get(fkey)
                if not hit or hit[1] > 1e-5:
                    continue
                sid = hit[0]
                if sid in ref_pos:
                    sctg, sidx = ref_pos[sid]
                    if sctg == ref_ctg and abs(sidx - ref_idx) <= 15:
                        syn_cnt += 1
        loc["syntenic_flanks"] = syn_cnt


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--metadata", required=True, help="Path to 1.0_genome_metadata.tsv")
    parser.add_argument("--pres-fasta", required=True, help="Path to 2.0_PREs.fasta")
    parser.add_argument("--genome-dir", required=True, help="Read-only directory of *.fna.gz")
    parser.add_argument("--geneml-dir", required=True, help="geneML dataset dir (gff/cds/protein)")
    parser.add_argument("--work-dir", default="02_pre_effector_survey/work", help="Step 2.1 work dir")
    parser.add_argument("--ref-accession", default="GCA_046718735.1", help="Reference accession for best-hit & synteny")
    parser.add_argument("--threads", type=int, default=8, help="Number of BLASTP threads")
    parser.add_argument("--bin-dir", default="", help="Directory containing makeblastdb and blastp")
    parser.add_argument(
        "--out-dir",
        default="02_pre_effector_survey/data/results",
        help="Output results directory",
    )
    args = parser.parse_args()

    pres = parse_pres_fasta(Path(args.pres_fasta))
    pre_names = sorted(pres.keys())
    qlen_map = {k: len(v) for k, v in pres.items()}

    with open(args.metadata, encoding="utf-8") as f:
        meta_rows = list(csv.DictReader(f, delimiter="\t"))

    genome_dir = Path(args.genome_dir)
    geneml_dir = Path(args.geneml_dir)
    work_dir = Path(args.work_dir)
    out_dir = Path(args.out_dir)
    out_dir.mkdir(parents=True, exist_ok=True)

    # Pass 1: parse GFFs and search results into clustered loci per genome
    per_genome_data: list[dict] = []
    for idx, mrow in enumerate(meta_rows, 1):
        prefix = mrow["Genome_Prefix"]
        mp_cds = parse_fasta_dict(work_dir / "miniprot_cds" / f"{prefix}_miniprot.cds.fasta")
        mp_prot = parse_fasta_dict(work_dir / "miniprot_protein" / f"{prefix}_miniprot.protein.fasta")
        mp_by_pre = parse_miniprot_gff(work_dir / "miniprot_gff" / f"{prefix}_miniprot.gff", mp_cds, mp_prot)
        tbl_by_pre = parse_tblastn_loci(work_dir / "tblastn" / f"{prefix}_tblastn.tsv", qlen_map)
        blp_by_pre = parse_blastp_hits(work_dir / "geneml_blastp" / f"{prefix}_blastp.tsv")
        gm_mrnas, gm_by_cs, gm_by_contig = parse_geneml_gff(geneml_dir / "gff" / f"{prefix}_geneml.gff3.gz")

        loci_by_pre = {}
        for pre in pre_names:
            loci = cluster_all_loci(
                mp_by_pre.get(pre, []),
                tbl_by_pre.get(pre, []),
                blp_by_pre.get(pre, {}),
                gm_mrnas,
                gm_by_cs,
            )
            loci.sort(key=locus_sort_key)
            loci_by_pre[pre] = loci

        per_genome_data.append(
            {
                "mrow": mrow,
                "acc": mrow["NCBI_Assembly_Accession"],
                "prefix": prefix,
                "mp_by_pre": mp_by_pre,
                "tbl_by_pre": tbl_by_pre,
                "blp_by_pre": blp_by_pre,
                "gm_mrnas": gm_mrnas,
                "gm_by_cs": gm_by_cs,
                "gm_by_contig": gm_by_contig,
                "loci_by_pre": loci_by_pre,
            }
        )
        if idx % 30 == 0 or idx == len(meta_rows):
            print(f"Pass 1 parsed {idx}/{len(meta_rows)} genomes", flush=True)

    # Pass 2: batched RBH & microsynteny against reference proteome, then re-sort loci
    run_batched_orthology_check(
        meta_rows, per_genome_data, pre_names, geneml_dir, args.ref_accession, args.bin_dir, args.threads
    )
    for gdata in per_genome_data:
        for pre in pre_names:
            gdata["loci_by_pre"][pre].sort(key=locus_sort_key)

    # Pass 3: sequence/genomic DNA QC and final diagnostic rows
    all_hits_rows: list[dict] = []
    diag_rows: list[dict] = []

    for idx, gdata in enumerate(per_genome_data, 1):
        mrow = gdata["mrow"]
        acc = mrow["NCBI_Assembly_Accession"]
        iso = mrow["Isolate_ID"]
        lineage = mrow["Host_Lineage"]
        clade = mrow["Clade_Label"]
        org = mrow["Organism_Name"]
        prefix = mrow["Genome_Prefix"]

        fna_gz = genome_dir / mrow["Genome_File"]
        contig_seqs: dict[str, str] = {}
        with gzip.open(fna_gz, "rt", encoding="utf-8") as handle:
            for rec in SeqIO.parse(handle, "fasta"):
                contig_seqs[rec.id] = str(rec.seq)

        gm_cds = parse_fasta_gz_dict(geneml_dir / "cds" / f"{prefix}_geneml_cds.fasta.gz")
        gm_prot = parse_fasta_gz_dict(geneml_dir / "protein" / f"{prefix}_geneml_protein.fasta.gz")

        for pre in pre_names:
            qlen = qlen_map[pre]
            mp_hits = gdata["mp_by_pre"].get(pre, [])
            tbl_loci = gdata["tbl_by_pre"].get(pre, [])
            blp_hits = gdata["blp_by_pre"].get(pre, {})
            loci = gdata["loci_by_pre"][pre]

            for loc_idx, loc in enumerate(loci, 1):
                cseq = contig_seqs.get(loc["contig"], "")
                best_mp_l = loc["best_mp"]
                best_tbl_l = loc["best_tbl"]
                best_gm_l = loc["best_gm"]
                gm_p_l = gm_prot.get(best_gm_l["mrna_id"], "").rstrip("*") if best_gm_l else ""
                blp_l = loc["blp_info"]
                orf_aa_l = longest_overlapping_1exon_orf(cseq, loc["start"], loc["end"], loc["strand"]) if cseq else 0

                all_hits_rows.append(
                    {
                        "NCBI_Assembly_Accession": acc,
                        "Isolate_ID": iso,
                        "Clade_Label": clade,
                        "PRE_Target": pre,
                        "Locus_Index": loc_idx,
                        "Locus_Region": f"{loc['contig']}:{loc['start']}-{loc['end']}({loc['strand']})",
                        "Miniprot_Region": best_mp_l["region_str"] if best_mp_l else "",
                        "Miniprot_Rank": best_mp_l["rank"] if best_mp_l else "",
                        "Miniprot_Identity": f"{best_mp_l['identity']:.3f}" if best_mp_l else "",
                        "Miniprot_Qcov": f"{best_mp_l['qcov']:.3f}" if best_mp_l else "",
                        "Miniprot_Frameshifts": best_mp_l["frameshift_count"] if best_mp_l else "",
                        "Tblastn_Region": best_tbl_l["region_str"] if best_tbl_l else "",
                        "Tblastn_Pident": f"{best_tbl_l['pident']:.2f}" if best_tbl_l else "",
                        "Tblastn_Qcov": f"{best_tbl_l['qcov']:.3f}" if best_tbl_l else "",
                        "Tblastn_Evalue": f"{best_tbl_l['evalue']:.2e}" if best_tbl_l else "",
                        "Geneml_Gene_ID": best_gm_l["mrna_id"] if best_gm_l else "",
                        "Geneml_Region": best_gm_l["region_str"] if best_gm_l else "",
                        "Geneml_Exons": best_gm_l["exons"] if best_gm_l else "",
                        "Geneml_Protein_Len": len(gm_p_l) if gm_p_l else "",
                        "Geneml_Blastp_Pident": f"{blp_l['pident']:.2f}" if blp_l else "",
                        "Geneml_Blastp_Qcov": f"{blp_l['qcov']:.3f}" if blp_l else "",
                        "Is_Ref_RBH": loc["is_ref_rbh"],
                        "Syntenic_Flanks_Count": loc["syntenic_flanks"],
                        "Single_Exon_ORF_AA": orf_aa_l,
                    }
                )

            primary = loci[0] if loci else None
            # Strictly associate evidence belonging to primary locus
            best_mp = primary["best_mp"] if primary else None
            best_tbl = primary["best_tbl"] if primary else None
            ov_gms = primary["ov_gms"] if primary else []
            best_gm = primary["best_gm"] if primary else None
            blp_info = primary["blp_info"] if primary else {}

            gm_id = best_gm["mrna_id"] if best_gm else ""
            gm_cds_seq = gm_cds.get(gm_id, "").upper() if gm_id else ""
            gm_prot_raw = gm_prot.get(gm_id, "").upper() if gm_id else ""
            gm_prot_clean = gm_prot_raw.rstrip("*")
            gm_has_stop = (
                ("yes" if gm_cds_seq[-3:] in ("TAA", "TAG", "TGA") else "no")
                if len(gm_cds_seq) >= 3
                else ""
            )

            if primary and primary["contig"] in contig_seqs:
                cseq = contig_seqs[primary["contig"]]
                clen = len(cseq)
                bounds = []
                if best_mp:
                    bounds.extend([best_mp["start"], best_mp["end"]])
                if best_gm:
                    bounds.extend([best_gm["cds_start"], best_gm["cds_end"]])
                cds_s = min(bounds) if bounds else primary["start"]
                cds_e = max(bounds) if bounds else primary["end"]
                edge_dist = min(cds_s - 1, clen - cds_e)
                cds_sub = cseq[cds_s - 1 : cds_e].upper()
                n_in_cds = cds_sub.count("N")
                has_n_cds = "yes" if n_in_cds > 0 else "no"
                w_s = max(0, cds_s - 101)
                w_e = min(clen, cds_e + 100)
                has_n_flank = "yes" if "N" in cseq[w_s:w_e].upper() else "no"
                span_bp = primary["end"] - primary["start"] + 1
                span_mod3 = span_bp % 3
                orf_aa = longest_overlapping_1exon_orf(cseq, primary["start"], primary["end"], primary["strand"])
                splice_str = (
                    check_canonical_splice_sites(cseq, best_gm["exon_coords"], best_gm["strand"])
                    if best_gm
                    else "NA"
                )
                primary_reg = f"{primary['contig']}:{primary['start']}-{primary['end']}({primary['strand']})"
            else:
                clen = edge_dist = span_bp = span_mod3 = orf_aa = n_in_cds = ""
                has_n_cds = has_n_flank = primary_reg = ""
                splice_str = "NA"

            cds_identical = (
                "yes"
                if (best_mp and gm_cds_seq and best_mp["cds_seq"] == gm_cds_seq)
                else ("no" if (best_mp or gm_cds_seq) else "")
            )
            prot_identical = (
                "yes"
                if (best_mp and gm_prot_clean and best_mp["prot_seq"].rstrip("*.") == gm_prot_clean)
                else ("no" if (best_mp or gm_prot_clean) else "")
            )

            ortho_copies = compute_ortholog_copy_count(loci)

            diag_rows.append(
                {
                    "NCBI_Assembly_Accession": acc,
                    "Isolate_ID": iso,
                    "Host_Lineage": lineage,
                    "Clade_Label": clade,
                    "Organism_Name": org,
                    "PRE_Target": pre,
                    "Query_Length_AA": qlen,
                    "Distinct_Genomic_Loci": len(loci),
                    "Ortholog_Copy_Count": ortho_copies,
                    "Primary_Locus_Region": primary_reg,
                    "Is_Ref_RBH": primary["is_ref_rbh"] if primary else "NA",
                    "Syntenic_Flanks_Count": primary["syntenic_flanks"] if primary else "NA",
                    "Miniprot_Hit_Count": len(mp_hits),
                    "Tblastn_Locus_Count": len(tbl_loci),
                    "Geneml_Blastp_Hit_Count": len(blp_hits),
                    "Miniprot_Region": best_mp["region_str"] if best_mp else "",
                    "Miniprot_Exons": best_mp["exons"] if best_mp else "",
                    "Miniprot_Rank": best_mp["rank"] if best_mp else "",
                    "Miniprot_Identity": f"{best_mp['identity']:.3f}" if best_mp else "",
                    "Miniprot_Query_Cov": f"{best_mp['qcov']:.3f}" if best_mp else "",
                    "Miniprot_Frameshift_Count": best_mp["frameshift_count"] if best_mp else "",
                    "Miniprot_StopCodon_Attr": ("yes" if best_mp["stop_codon_attr"] else "no") if best_mp else "",
                    "Miniprot_Internal_Stop_Count": best_mp["internal_stops"] if best_mp else "",
                    "Miniprot_Has_Start": ("yes" if best_mp["has_start"] else "no") if best_mp else "",
                    "Miniprot_Has_Stop": ("yes" if best_mp["has_stop"] else "no") if best_mp else "",
                    "Miniprot_Protein_Len": best_mp["prot_len"] if best_mp else "",
                    "Miniprot_CDS_Seq": best_mp["cds_seq"] if best_mp else "",
                    "Miniprot_Protein_Seq": best_mp["prot_seq"].rstrip("*") if best_mp else "",
                    "Geneml_Gene_ID": gm_id,
                    "Geneml_Region": best_gm["region_str"] if best_gm else "",
                    "Geneml_Exons": best_gm["exons"] if best_gm else "",
                    "Geneml_Score": best_gm["score"] if best_gm else "",
                    "Geneml_Overlap_Count": len(ov_gms),
                    "Geneml_Has_Start": ("yes" if gm_prot_clean.startswith("M") else "no") if gm_prot_clean else "",
                    "Geneml_Has_Stop": gm_has_stop,
                    "Geneml_Internal_Stop_Count": gm_prot_clean.count("*") if gm_prot_clean else "",
                    "Geneml_Protein_Len": len(gm_prot_clean) if gm_prot_clean else "",
                    "Geneml_Length_Ratio_vs_Query": f"{len(gm_prot_clean) / qlen:.3f}" if gm_prot_clean else "",
                    "Geneml_Blastp_Pident": f"{blp_info['pident']:.2f}" if blp_info else "",
                    "Geneml_Blastp_Qcov": f"{blp_info['qcov']:.3f}" if blp_info else "",
                    "Geneml_Blastp_Scov": f"{blp_info['scov']:.3f}" if blp_info else "",
                    "Geneml_Blastp_Evalue": f"{blp_info['evalue']:.2e}" if blp_info else "",
                    "Geneml_CDS_Identical_To_Miniprot": cds_identical,
                    "Geneml_Protein_Identical_To_Miniprot": prot_identical,
                    "Geneml_CDS_Seq": gm_cds_seq,
                    "Geneml_Protein_Seq": gm_prot_clean,
                    "Tblastn_Region": best_tbl["region_str"] if best_tbl else "",
                    "Tblastn_Pident": f"{best_tbl['pident']:.2f}" if best_tbl else "",
                    "Tblastn_Qcov": f"{best_tbl['qcov']:.3f}" if best_tbl else "",
                    "Tblastn_Evalue": f"{best_tbl['evalue']:.2e}" if best_tbl else "",
                    "Tblastn_Bitscore": f"{best_tbl['sum_bitscore']:.1f}" if best_tbl else "",
                    "Tblastn_Has_Internal_Stop": ("yes" if best_tbl["has_internal_stop"] else "no") if best_tbl else "",
                    "Contig_Length": clen,
                    "Dist_To_Contig_Edge_bp": edge_dist,
                    "Has_Assembly_N_In_CDS": has_n_cds,
                    "Assembly_N_Count_In_CDS": n_in_cds,
                    "Has_Assembly_N_In_Flank100": has_n_flank,
                    "Genomic_Span_bp": span_bp,
                    "Primary_Locus_Span_Mod3": span_mod3,
                    "Single_Exon_ORF_AA": orf_aa,
                    "Has_Canonical_Splice_Sites": splice_str,
                }
            )

        if idx % 20 == 0 or idx == len(per_genome_data):
            print(f"Pass 3 DNA/sequence QC finished {idx}/{len(per_genome_data)} genomes", flush=True)

    diag_rows.sort(key=lambda r: (r["PRE_Target"], r["Clade_Label"], r["Isolate_ID"], r["NCBI_Assembly_Accession"]))
    all_hits_rows.sort(
        key=lambda r: (r["PRE_Target"], r["Clade_Label"], r["Isolate_ID"], int(r["Locus_Index"]))
    )

    if all_hits_rows:
        hits_path = out_dir / "2.2_pre_all_hits.tsv"
        with open(hits_path, "w", encoding="utf-8", newline="") as f:
            w = csv.DictWriter(f, fieldnames=list(all_hits_rows[0].keys()), delimiter="\t")
            w.writeheader()
            w.writerows(all_hits_rows)

    diag_path = out_dir / "2.2_pre_locus_diagnostics.tsv"
    with open(diag_path, "w", encoding="utf-8", newline="") as f:
        w = csv.DictWriter(f, fieldnames=list(diag_rows[0].keys()), delimiter="\t")
        w.writeheader()
        w.writerows(diag_rows)

    print(f"Wrote {len(diag_rows)} diagnostic rows and {len(all_hits_rows)} hit rows.")


if __name__ == "__main__":
    main()
