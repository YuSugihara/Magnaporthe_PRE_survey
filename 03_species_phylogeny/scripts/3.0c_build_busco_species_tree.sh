#!/usr/bin/env bash
# Step 3.0c (upstream reference): Build concatenated BUSCO supermatrix and infer ML species tree.
# Expects per-genome BUSCO (sordariomycetes_odb12) folders in BUSCO_INPUT_DIR.

set -euo pipefail

BUSCO_INPUT_DIR="${1:-03_species_phylogeny/work/busco_results}"
WORK_DIR="${2:-03_species_phylogeny/work}"
OUT_TREE="${3:-03_species_phylogeny/data/inputs/3.0_busco_supermatrix.tree}"
N_THREADS="${N_THREADS:-16}"
MAX_MISSING_RATIO="${MAX_MISSING_RATIO:-0.1}"

SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
BUSCO_FASTA_DIR="${WORK_DIR}/busco_seqs"
BUSCO_ALN_DIR="${WORK_DIR}/busco_seqs_aln"
BUSCO_FILLED_DIR="${WORK_DIR}/busco_seqs_aln_filled"
SUPERMATRIX="${WORK_DIR}/3.0_busco_supermatrix.fasta"

rm -rf "${BUSCO_FASTA_DIR}" "${BUSCO_ALN_DIR}" "${BUSCO_FILLED_DIR}"
mkdir -p "${BUSCO_FASTA_DIR}" "${BUSCO_ALN_DIR}" "${BUSCO_FILLED_DIR}" "$(dirname "${OUT_TREE}")"

python3 "${SCRIPT_DIR}/3.0a_extract_busco_fasta.py" "${BUSCO_INPUT_DIR}" "${BUSCO_FASTA_DIR}" --threads "${N_THREADS}"

export BUSCO_ALN_DIR
run_mafft_clipkit() {
  local faa="$1"
  local prefix
  prefix="$(basename "${faa}" .faa)"
  mafft "${faa}" > "${BUSCO_ALN_DIR}/${prefix}_aln.faa"
  clipkit "${BUSCO_ALN_DIR}/${prefix}_aln.faa" -m gappy -g 0.9 -o "${BUSCO_ALN_DIR}/${prefix}_aln.clip.faa"
}
export -f run_mafft_clipkit

find "${BUSCO_FASTA_DIR}" -name "*.faa" -print0 | xargs -0 -P "${N_THREADS}" -I{} bash -c 'run_mafft_clipkit "$@"' _ {}

python3 "${SCRIPT_DIR}/3.0b_fill_missing_samples.py" "${BUSCO_INPUT_DIR}" "${BUSCO_ALN_DIR}" "${BUSCO_FILLED_DIR}" --max-missing-ratio "${MAX_MISSING_RATIO}"

seqkit concat --full "${BUSCO_FILLED_DIR}"/*_aln.clip.faa > "${SUPERMATRIX}"
VeryFastTree -threads "${N_THREADS}" "${SUPERMATRIX}" > "${OUT_TREE}"
