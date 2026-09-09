#!/usr/bin/env bash
#SBATCH --job-name=methylkit-cx
#SBATCH --partition=norm
#SBATCH --cpus-per-task=4
#SBATCH --mem=32g
#SBATCH --time=24:00:00
#SBATCH --output=slurm-%x-%j.out

set -euo pipefail

repo_dir="${METHYLKIT_REPO_DIR:-${SLURM_SUBMIT_DIR:-$PWD}}"
if [[ ! -f "${repo_dir}/bin/run_methylkit_summary.R" ]]; then
  echo "Cannot locate the repository under ${repo_dir}. Submit from the repository root or export METHYLKIT_REPO_DIR." >&2
  exit 2
fi

module load miniconda/25.9.1
source "$(conda info --base)/etc/profile.d/conda.sh"
conda activate methylkit-cx

Rscript "${repo_dir}/bin/run_methylkit_summary.R" --cores "${SLURM_CPUS_PER_TASK:-1}" "$@"
