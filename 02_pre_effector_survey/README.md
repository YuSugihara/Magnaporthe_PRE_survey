# 02_pre_effector_survey — Identification, Classification & Conservation of `PRE1`–`PRE7`

Identification, curation, and sequence conservation analysis of the seven Pmk1-regulated effectors (`PRE1`–`PRE7`) based on `geneML` predictions, `miniprot`, `TBLASTN`, and `BLASTP` across 106 *Magnaporthe* genomes (`97` *M. oryzae*, `7` *M. grisea*, `2` *M. pennisetigena*).

## Pipeline Overview

- `data/inputs/`
  - [`2.0_PREs.fasta`](data/inputs/2.0_PREs.fasta) — Reference `Guy11` amino-acid sequences for `PRE1`–`PRE7` (`302`, `172`, `189`, `323`, `126`, `322`, `121` aa).
- `scripts/`
  - [`2.1_run_pre_searches.py`](scripts/2.1_run_pre_searches.py) — Runs `miniprot` (`v0.18`), `tblastn`, and `blastp` (`BLAST+ v2.16.0` against `geneML` proteomes; E-value `<= 1e-2`) across all 106 assemblies.
  - [`2.2_extract_pre_diagnostics.py`](scripts/2.2_extract_pre_diagnostics.py) — Clusters co-localized evidence strictly per locus, searches candidate models and `±5` flanking genes against the `Guy11` proteome for loci with `<70%` local identity or multiple hits (`176/742` pairs), measures distance to contig ends, checks `N` bases strictly within CDS boundaries vs. 100-bp flanks, and finds the longest unbroken single-exon genomic ORF.
  - [`2.3_classify_and_export_pres.py`](scripts/2.3_classify_and_export_pres.py) — Applies deterministic 4-state classification rules and exports curated FASTA sequence sets.
  - [`2.4_align_and_check_conservation.py`](scripts/2.4_align_and_check_conservation.py) — Generates `MAFFT L-INS-i` (`v7.526`) protein alignments and summarizes sequence identity and `Guy11` minimal proline-directed (`S/T-P`) motif conservation.

## Four-State Classification Criteria

Applied deterministically in order per genome × PRE locus (`n = 742` pairs). Local sequence identity (`Best_Identity_Pct`) is the maximum of `miniprot`, HSP-weighted `tblastn`, and top-HSP `blastp` amino-acid identity:

1. **`Missing`**: No locus detected, or `<70%` local identity without best-hit or flanking-synteny support.
2. **`Incomplete (assembly)`**: Assembly break within or bordering a locus lacking a complete single-exon ORF:
   - Internal `N` gap strictly within the coding locus (`Assembly_N_Count_In_CDS > 0`), OR
   - Contig-edge truncation (`Dist_To_Contig_Edge_bp <= 50` without a complete start-to-stop 1-exon ORF), OR
   - Flanking `N`-gap truncation missing a start/stop codon without frameshifts.
3. **`Intact`**: Complete unbroken single-exon orthologue, satisfied by either:
   - `>=70%` local identity (`geneML` 1-exon complete ORF with `>=85%` query length and `>=80%` query coverage — accommodating length polymorphisms — OR complete 1-exon `miniprot` ORF rescued within `<=300 bp` of a contig boundary where *de novo* gene calling stops near contig ends, as in `PRE5` for `IB33`, `IC17`, `Y34`), OR
   - `<70%` local identity complete single-exon `geneML` gene (`>=70%` query length, `confidence >= 0.80`, no frameshifts/internal stops) supported by a `BLASTP` best hit to the corresponding `Guy11` PRE and/or `>=1` flanking gene (`±5` window) matching within `±15` genes on the same `Guy11` contig (all 62 *M. grisea* and *M. pennisetigena* intact orthologues; `PRE3`, `PRE5`, `PRE6`, and `PRE7` retain homology across most of their length, whereas `PRE1`, `PRE2`, and *M. grisea* `PRE4` share primarily N-terminal homology supported by flanking synteny).
4. **`Disrupted`**: Remaining continuous-contig orthologous loci carrying putative coding disruptions (frameshifts, premature stop codons, start-codon loss, or multi-exon splits scoring `0.61–0.77` vs. `0.84–0.98` for intact 1-exon loci).
   - **Important technical caveats**: `15 / 24` putative `Disrupted` calls occur within a single Oxford Nanopore-based *Oryza* assembly cohort (`PRJEB40915`: `AG002`, `AG006`, `AG032`, `AG038`, `AG039`, `AG098`, `PR003`, `San_Andrea`) with 1-bp homopolymer indels and lower genome-wide mean `geneML` scores (`0.835–0.858` vs. overall median `0.883`), likely reflecting residual sequencing indels rather than biological pseudogenization. Additionally, `DsLIZ` `PRE4` lacks a `miniprot` alignment and is flagged solely from a 3-exon `geneML` model, and `BTBa-B2` `PRE6` has a 2-exon `geneML` prediction overlapping an unbroken 454-aa 1-exon genomic ORF (`miniprot` `FS=0`).

### Why `Incomplete (assembly)` Concentrates in Non-*Oryza* `PRE6`

Of the `30` `Incomplete (assembly)` calls across the dataset, `23` (`76.7%`) occur in **`PRE6`** — all in non-*Oryza* assemblies that are mostly fragmented short-read assemblies (plus `WBKY11`). Non-*Oryza* *M. oryzae* `PRE6` carries multiple tandem copies of a 189-bp (`63-aa`, `PKEPKEPK`-containing) intragenic repeat starting around residue `214`:
- Long-read *Triticum* and *Eleusine* assemblies (`B71`, `Br48`, `T3`, `Br62`) carry four copies (`511 aa`), whereas short-read *Triticum* assemblies often collapse to `385 aa` or `322 aa`.
- All `17` contig-edge truncated `PRE6` loci break inside this repeat (`214–284 aa`, `<=31 bp` from contig ends), and all `6` scaffold `N`-gap `PRE6` loci contain `284–873 bp` of `N` bases directly within the repeat region.
- In contrast, *Oryza* `PRE6` carries `1` repeat copy (`322 aa`) with `0/35` assembly breaks (all `35` *Oryza* assemblies median `Contig N50 = 4.13 Mb`, `39` contigs).

## Summary Counts Across 106 Genomes

| PRE | Query (aa) | Intact | Disrupted | Incomplete (assembly) | Missing | Multi-copy (>1) | Guy11 `S/T-P` >=95% Conserved |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | --- |
| **PRE1** | 302 | 103 | 3 | 0 | 0 | 0 | 9 / 9 |
| **PRE2** | 172 | 103 | 2 | 1 | 0 | 0 | 6 / 6 |
| **PRE3** | 189 | 106 | 0 | 0 | 0 | 1 (`KEN54-20`, 2 copies*) | 3 / 3 |
| **PRE4** | 323 | 103 | 3 | 0 | 0 | 0 | 1 / 1 |
| **PRE5** | 126 | 86 | 9 | 4 | 7 (*Oryza*) | 0 | 0 / 0 |
| **PRE6** | 322 | 77 | 6 | 23 | 0 | 0 | 6 / 6 |
| **PRE7** | 121 | 102 | 1 | 2 | 1 (`SSFL14-3`) | 0 | 6 / 6 |
| **Total** | — | **680** | **24** | **30** | **8** | **1** | **31 / 31** |

`Intact` comprises `618` *M. oryzae* loci and `62` *M. grisea* / *M. pennisetigena* loci (distinguished in `Classification_Detail` within [`2.3_pre_classification_table.tsv`](data/results/2.3_pre_classification_table.tsv)).

\*`KEN54-20` carries two identical intact `PRE3` copies on separate contigs within a duplicated syntenic block (`>=8/10` matching flanking genes; assembly redundancy cannot be excluded).

## Curated Outputs

- Tables (`data/results/`): [`2.2_pre_all_hits.tsv`](data/results/2.2_pre_all_hits.tsv), [`2.2_pre_locus_diagnostics.tsv`](data/results/2.2_pre_locus_diagnostics.tsv), [`2.3_pre_classification_table.tsv`](data/results/2.3_pre_classification_table.tsv) (includes plain-English `Classification_Detail` reasons per locus), [`2.3_pre_matrix_wide.tsv`](data/results/2.3_pre_matrix_wide.tsv), [`2.3_pre_summary_by_lineage.tsv`](data/results/2.3_pre_summary_by_lineage.tsv), [`2.4_pre_alignment_conservation.tsv`](data/results/2.4_pre_alignment_conservation.tsv).
- Sequences (`data/results/sequences/`): `intact_moryzae/` (within-*M. oryzae* intact set for residue/motif conservation), `intact_all_magnaporthe/` (includes *M. grisea* & *M. pennisetigena*), `all_detected/`.
- Alignments (`data/results/alignments/`): `MAFFT L-INS-i` protein MSAs (`intact_moryzae/` and `intact_all_magnaporthe/`).
