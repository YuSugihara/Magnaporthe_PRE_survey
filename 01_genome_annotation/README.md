# 01_genome_annotation — `geneML` Annotation Across 106 *Magnaporthe* Genomes

De novo fungal gene prediction across 106 *Magnaporthe* assemblies (`97` *M. oryzae* across nine lineages, `7` *M. grisea*, and `2` *M. pennisetigena*) using `geneML` v1.5.0 with `--max-transcripts 1`.

## Contents

- `data/inputs/`
  - [`1.0_genome_metadata.tsv`](data/inputs/1.0_genome_metadata.tsv) — Assembly metadata for all 106 genomes sorted by accession (isolate ID, host lineage, clade label, organism name, assembly filename, and filename prefix).
- `scripts/`
  - [`geneml_mlx.py`](scripts/geneml_mlx.py) — Apple Silicon (`MLX` FP32 GPU + persistent `Numba` CPU workers) acceleration wrapper around `geneML` v1.5.0.
  - [`1.1_run_geneml_batch.py`](scripts/1.1_run_geneml_batch.py) — Batch runner producing compressed `_geneml.gff3.gz`, `_geneml_cds.fasta.gz`, `_geneml_protein.fasta.gz`, and `_geneml.log.gz` per assembly.
  - [`1.2_summarize_annotations.py`](scripts/1.2_summarize_annotations.py) — Aggregates per-genome gene, exon, single-exon fraction, CDS length, and `geneML` gene score statistics.
- `data/results/`
  - [`1.2_geneml_annotation_stats.tsv`](data/results/1.2_geneml_annotation_stats.tsv) — Per-genome annotation summary metrics across all 106 assemblies.

## Usage

```bash
# 1. Batch annotate genome assemblies (.fna.gz) using Apple MLX backend (or --backend cpu)
python 01_genome_annotation/scripts/1.1_run_geneml_batch.py \
  --metadata 01_genome_annotation/data/inputs/1.0_genome_metadata.tsv \
  --genome-dir /path/to/genome_fastas \
  --output-dir /path/to/geneml_outputs \
  --backend mlx --workers 12 --max-transcripts 1

# 2. Summarize genome-wide annotation statistics
python 01_genome_annotation/scripts/1.2_summarize_annotations.py \
  --metadata 01_genome_annotation/data/inputs/1.0_genome_metadata.tsv \
  --genome-dir /path/to/genome_fastas \
  --geneml-dir /path/to/geneml_outputs \
  --output-tsv 01_genome_annotation/data/results/1.2_geneml_annotation_stats.tsv
```

## Summary Across 106 Genomes

- **MLX Inference Wrapper**: `geneml_mlx.py` translates `geneML` v1.5.0's Keras Conv1D model to Apple Silicon `MLX` FP32 while keeping `geneML`'s unmodified sequence preprocessing and Numba gene caller, yielding identical gene models (CDS coordinates and protein sequences) to CPU `geneML` on `Guy11` (`GCA_046718735.1`).
- **Batch Completion**: `106 / 106` assemblies annotated (`0` errors).
- **Annotation Metrics ([`1.2_geneml_annotation_stats.tsv`](data/results/1.2_geneml_annotation_stats.tsv))**:
  - Predicted protein-coding genes per genome: median **12,226** (range `10,954–15,503`), with `1:1` parity across GFF `gene`, `CDS`, and `protein` counts.
  - Single-exon gene fraction: median **31.8%**; mean exons per gene: `2.32–2.56`.
  - Median of per-genome mean `geneML` gene scores: **0.883**.
