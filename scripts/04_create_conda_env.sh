#!/bin/bash
set -euo pipefail

SCRIPT_DIR="$(cd -- "$(dirname -- "${BASH_SOURCE[0]}")" && pwd)"
PROJECT_ROOT="$(cd -- "$SCRIPT_DIR/.." && pwd)"
cd "$PROJECT_ROOT"

module load miniforge3/24.9.2-0
eval "$(conda shell.bash hook)"

if conda env list | awk '$1 == "hiv-comp-env" { found = 1 } END { exit !found }'; then
    conda env update --name hiv-comp-env --file hiv-comp-env.yml --prune
else
    conda env create --file hiv-comp-env.yml
fi

conda activate hiv-comp-env
python -c "import Bio; print('hiv-comp-env is ready; Biopython', Bio.__version__)"
for executable in datasets mafft iqtree3 unzip; do
    if ! command -v "$executable" >/dev/null 2>&1; then
        echo "ERROR: $executable is missing from hiv-comp-env." >&2
        exit 1
    fi
done
echo "NCBI Datasets, MAFFT, IQ-TREE, and unzip executables are available."
conda deactivate

mkdir -p results
