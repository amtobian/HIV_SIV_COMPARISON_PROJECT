#!/bin/bash
#SBATCH --job-name=FULL_HIV_COMPARISON_PIPELINE
#SBATCH --nodes=1 # how many physical machines in the cluster
#SBATCH --ntasks=1 # how many separate 'tasks' (stick to 1)
#SBATCH --cpus-per-task=8
#SBATCH --mem=8G
#SBATCH --time=2-00:00
#SBATCH --mail-type=FAIL,BEGIN,END # when to email you
#SBATCH --mail-user=amtobian@wm.edu # who to email
#SBATCH -o FULL_HIV_COMPARISON_PIPELINE_%j.out #STDOUT to file (%j is jobID)
#SBATCH -e FULL_HIV_COMPARISON_PIPELINE_%j.err #STDERR to file (%j is jobID)

set -euo pipefail

PROJECT_ROOT="${SLURM_SUBMIT_DIR:-$PWD}"
cd "$PROJECT_ROOT"

if [[ ! -f scripts/00_setup_file_directory.sh ]]; then
    echo "ERROR: Submit pipeline.sbatch from the project root directory." >&2
    exit 1
fi

# Set up directories and the Conda environment.
bash scripts/00_setup_file_directory.sh
bash scripts/04_create_conda_env.sh

# Download, extract, and verify all datasets before removing the archives.
bash scripts/01_download_data.sbatch
bash scripts/02_unpack_data.sh

for dataset in \
    HIV/HIV HIV/HIV1 HIV/HIV2 HIV/HIV3 HIV/Siminian-HIV SIV/SIV; do
    dataset_data="$HOME/scr10/data_project/$dataset/ncbi_dataset/data"
    for required_file in data_report.jsonl genomic.fna; do
        if [[ ! -s "$dataset_data/$required_file" ]]; then
            echo "ERROR: Expected nonempty extracted file: $dataset_data/$required_file" >&2
            exit 1
        fi
    done
done

bash scripts/03_clean_up_data_folder.sh

# Extract, align, and summarize the three regions.
bash scripts/05_compare.sh

# Create the pairwise identity heatmap.
bash scripts/07_pairwise_identity.sh

# Create sliding-window profiles and plots.
bash scripts/08_sliding_window_profiles.sh

# Run statistical comparisons and create their forest plot.
bash scripts/10_statistical_diversity.sh
(
    module load miniforge3/24.9.2-0
    eval "$(conda shell.bash hook)"
    conda activate hiv-comp-env
    python scripts/11_plot_statistical_diversity.py
    conda deactivate
)

echo "Pipeline Complete!" 