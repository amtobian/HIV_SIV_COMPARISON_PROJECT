#!/bin/bash
set -ueo pipefail

SCRIPT_DIR="$(cd -- "$(dirname -- "${BASH_SOURCE[0]}")" && pwd)"
PROJECT_ROOT="$(cd -- "$SCRIPT_DIR/.." && pwd)"
cd "$PROJECT_ROOT"

module load miniforge3/24.9.2-0
eval "$(conda shell.bash hook)"
conda activate hiv-comp-env

for executable in mafft iqtree3; do
    if ! command -v "$executable" >/dev/null 2>&1; then
        echo "ERROR: $executable is missing from hiv-comp-env; run scripts/04_create_conda_env.sh first." >&2
        exit 1
    fi
done

# extract the conserved regions from the sequences - gag or pol 
bash "$SCRIPT_DIR/06a_extract_regions.sh"
# multiple sequence alignment of the extracted conserved regions - use MAFFT
mafft --auto --thread 8 results/gag.fasta > results/gag.aln.fasta
# use IQ-TREE to build the phylogenetic tree from the aligned sequences
iqtree3 -s results/gag.aln.fasta -m MFP -B 1000 --alrt 1000 -T AUTO --prefix results/gag


# deactivate conda
conda deactivate