# Magnaporthe PRE Effector Survey

Comparative genomics scripts and analysis outputs for surveying the seven Pmk1-regulated effectors (`PRE1`–`PRE7`) across 106 *Magnaporthe* genome assemblies (97 *M. oryzae* across nine lineages, 7 *M. grisea*, and 2 *M. pennisetigena*).

<p align="center">
  <img src="03_species_phylogeny/data/results/3.2_magnaporthe_pre_phylogeny_circular.png" alt="PRE1-PRE7 distribution across 106 Magnaporthe genome assemblies mapped onto the BUSCO species phylogeny" width="440">
  <br>
  <em>Distribution of PRE1–PRE7 across 106 Magnaporthe genome assemblies mapped onto the BUSCO species phylogeny.</em>
</p>

## Repository Structure

```text
Magnaporthe_PRE_survey/
├── environment.yml                  # Conda/mamba software dependencies
├── 01_genome_annotation/            # De novo fungal gene prediction (geneML v1.5.0 / MLX GPU)
│   ├── data/inputs/                 # 1.0_genome_metadata.tsv (106 genomes)
│   ├── data/results/                # 1.2_geneml_annotation_stats.tsv
│   └── scripts/                     # geneml_mlx.py, 1.1_run_geneml_batch.py, 1.2_summarize_annotations.py
├── 02_pre_effector_survey/          # PRE1-PRE7 homology search, classification, and alignments
│   ├── data/inputs/                 # 2.0_PREs.fasta (Guy11 reference queries)
│   ├── data/results/                # Classification tables, FASTAs, and MAFFT L-INS-i alignments
│   └── scripts/                     # 2.1 through 2.4 scripts
└── 03_species_phylogeny/            # BUSCO supermatrix species phylogeny & ggtree visualizations
    ├── data/inputs/                 # 3.0_busco_supermatrix.tree
    ├── data/results/                # Midpoint-rooted tree, rectangular & circular ggtree figures
    └── scripts/                     # 3.0a–3.0c BUSCO tree scripts, 3.0_midpoint_root_tree.py, 3.1 & 3.2 ggtree scripts
```

## Usage

Run all commands from the repository root (`Magnaporthe_PRE_survey/`):

```bash
# Step 1: De novo gene annotation (or supply pre-computed geneML directory)
python 01_genome_annotation/scripts/1.1_run_geneml_batch.py \
  --metadata 01_genome_annotation/data/inputs/1.0_genome_metadata.tsv \
  --genome-dir /path/to/genomes \
  --output-dir /path/to/geneml_out \
  --backend mlx --workers 12 --max-transcripts 1

python 01_genome_annotation/scripts/1.2_summarize_annotations.py \
  --metadata 01_genome_annotation/data/inputs/1.0_genome_metadata.tsv \
  --genome-dir /path/to/genomes \
  --geneml-dir /path/to/geneml_out \
  --output-tsv 01_genome_annotation/data/results/1.2_geneml_annotation_stats.tsv

# Step 2: PRE1-PRE7 homology search, classification, and alignment conservation
python 02_pre_effector_survey/scripts/2.1_run_pre_searches.py \
  --metadata 01_genome_annotation/data/inputs/1.0_genome_metadata.tsv \
  --pres-fasta 02_pre_effector_survey/data/inputs/2.0_PREs.fasta \
  --genome-dir /path/to/genomes \
  --geneml-dir /path/to/geneml_out
python 02_pre_effector_survey/scripts/2.2_extract_pre_diagnostics.py \
  --metadata 01_genome_annotation/data/inputs/1.0_genome_metadata.tsv \
  --pres-fasta 02_pre_effector_survey/data/inputs/2.0_PREs.fasta \
  --genome-dir /path/to/genomes \
  --geneml-dir /path/to/geneml_out \
  --ref-accession GCA_046718735.1
python 02_pre_effector_survey/scripts/2.3_classify_and_export_pres.py
python 02_pre_effector_survey/scripts/2.4_align_and_check_conservation.py

# Step 3: Midpoint-rooted species phylogeny & ggtree visualizations
# (Optional upstream BUSCO tree inference: bash 03_species_phylogeny/scripts/3.0c_build_busco_species_tree.sh)
python 03_species_phylogeny/scripts/3.0_midpoint_root_tree.py
Rscript 03_species_phylogeny/scripts/3.1_plot_rectangular_phylogeny.R
Rscript 03_species_phylogeny/scripts/3.2_plot_circular_phylogeny.R
```

## Figures

- **Species Phylogeny (Circular)**: [`03_species_phylogeny/data/results/3.2_magnaporthe_pre_phylogeny_circular.png`](03_species_phylogeny/data/results/3.2_magnaporthe_pre_phylogeny_circular.png) ([`.pdf`](03_species_phylogeny/data/results/3.2_magnaporthe_pre_phylogeny_circular.pdf), [`.svg`](03_species_phylogeny/data/results/3.2_magnaporthe_pre_phylogeny_circular.svg))
- **Species Phylogeny (Rectangular)**: [`03_species_phylogeny/data/results/3.1_magnaporthe_pre_phylogeny_rectangular.png`](03_species_phylogeny/data/results/3.1_magnaporthe_pre_phylogeny_rectangular.png) ([`.pdf`](03_species_phylogeny/data/results/3.1_magnaporthe_pre_phylogeny_rectangular.pdf), [`.svg`](03_species_phylogeny/data/results/3.1_magnaporthe_pre_phylogeny_rectangular.svg))

## Data Availability

NCBI Assembly accessions for all 106 genomes are listed in [`01_genome_annotation/data/inputs/1.0_genome_metadata.tsv`](01_genome_annotation/data/inputs/1.0_genome_metadata.tsv) (blank `Publication` entries correspond to assemblies retrieved directly from NCBI Assembly records without an associated linked publication).
