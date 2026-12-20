# 03_species_phylogeny — BUSCO Species Phylogeny & `ggtree` Visualizations

Rectangular and circular phylogenetic visualizations mapping the 4-state conservation profiles of `PRE1`–`PRE7` onto the 106-genome *Magnaporthe* BUSCO species tree.

## Tree Construction

- **Marker Set**: Single-copy orthologues extracted from each assembly using BUSCO (`v5.8.3`, `sordariomycetes_odb12` dataset; `4,492` BUSCOs).
- **Alignment & Trimming**: Per-locus alignments with `MAFFT`, trimmed with `ClipKit` (`-m gappy -g 0.9`), and concatenated across `4,363` loci present in `>=90%` of assemblies into a `2,532,405`-aa supermatrix (`seqkit concat --full`).
- **Inference & Rooting**: Approximately maximum-likelihood tree inferred with `VeryFastTree` (default JTT+CAT protein model, SH-like local branch support) and midpoint-rooted with Biopython (`v1.85`, `Bio.Phylo.BaseTree.Tree.root_at_midpoint()`).

## Contents

- `data/inputs/`
  - [`3.0_busco_supermatrix.tree`](data/inputs/3.0_busco_supermatrix.tree) — 106-tip Newick species tree (`<NCBI_Assembly_Accession>_sordariomycetes_odb12`).
- `scripts/`
  - [`3.0a_extract_busco_fasta.py`](scripts/3.0a_extract_busco_fasta.py), [`3.0b_fill_missing_samples.py`](scripts/3.0b_fill_missing_samples.py), & [`3.0c_build_busco_species_tree.sh`](scripts/3.0c_build_busco_species_tree.sh) — Upstream BUSCO single-copy orthologue extraction (`sordariomycetes_odb12`), per-locus `MAFFT` + `ClipKit` (`-m gappy -g 0.9`) trimming, `<=10%` missing-taxon filtering/gap padding, `seqkit concat` supermatrix construction, and `VeryFastTree` inference.
  - [`3.0_midpoint_root_tree.py`](scripts/3.0_midpoint_root_tree.py) — Midpoint-roots the species tree via Biopython and applies topology-preserving internal-node rotation to group all 11 clades across the nine *M. oryzae* lineages and two outgroup species contiguously.
  - [`3.1_plot_rectangular_phylogeny.R`](scripts/3.1_plot_rectangular_phylogeny.R) — Renders the rectangular phylogeny with pastel clade shading, straight extended horizontal clade dividers and italicized lineage labels, white-rimmed `Branch support >= 0.95` node circles, and a unified lower-left vertical legend + `0.01` scale bar block.
  - [`3.2_plot_circular_phylogeny.R`](scripts/3.2_plot_circular_phylogeny.R) — Renders the circular fan phylogeny with pastel clade wedges, radial clade dividers and outer italicized clade labels, outer-to-inner `PRE1`–`PRE7` rings, and a unified bottom-left vertical legend + calibrated `0.01` scale bar block.
- `data/results/`
  - [`3.0_busco_supermatrix_midpoint.tree`](data/results/3.0_busco_supermatrix_midpoint.tree)
  - [`3.1_magnaporthe_pre_phylogeny_rectangular.png`](data/results/3.1_magnaporthe_pre_phylogeny_rectangular.png) (`.pdf`, `.svg`)
  - [`3.2_magnaporthe_pre_phylogeny_circular.png`](data/results/3.2_magnaporthe_pre_phylogeny_circular.png) (`.pdf`, `.svg`)

Both SVG outputs are post-processed (`sanitize_svg_for_affinity`) to strip `<clipPath>` blocks and `textLength`/`lengthAdjust` attributes and inject explicit `fill='none'` on unfilled strokes/shapes for clean vector editing in Affinity Designer / Inkscape.

## Usage

```bash
python 03_species_phylogeny/scripts/3.0_midpoint_root_tree.py
Rscript 03_species_phylogeny/scripts/3.1_plot_rectangular_phylogeny.R
Rscript 03_species_phylogeny/scripts/3.2_plot_circular_phylogeny.R
```

## Visual Encoding

- **Tree Style**: Monochrome charcoal-black branches (`#222222`), with filled black node circles indicating `Branch support >= 0.95` (SH-like local support); scale bar = `0.01` substitutions per site.
- **Lineage Shading**: Pastel clade background shading across the tip-label zone, thin clade boundary dividers, and direct italicized clade labels:
  - *M. oryzae* (nine lineages): `Oryza` (`#A8CF8E`), `Setaria` (`#EAE78A`), `Brachiaria 2` (`#C8935E`), `Triticum` (`#B9A8E8`), `Lolium` (`#8FD3E8`), `Eleusine` (`#F7C8A0`), `Eragrostis` (`#F2E68A`), `Stenotaphrum` (`#F09A8E`), `Brachiaria 1` (`#B88856`).
  - Outgroups: `M. grisea` (`#D2D5DA`), `M. pennisetigena` (`#95E6CE`).
- **PRE1–PRE7 Status**:
  - `Intact` (`#0072B2`), `Disrupted` (`#D97757`), `Incomplete (assembly)` (`#D4D8DD`), `Missing` (`#FFFFFF`).
  - `KEN54-20` carries two identical intact `PRE3` copies within a duplicated syntenic block (recorded in the summary tables).
