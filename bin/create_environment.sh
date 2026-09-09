#!/usr/bin/env bash
set -euo pipefail

repo_dir="$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)"
module load miniconda/25.9.1
source "$(conda info --base)/etc/profile.d/conda.sh"

conda env create \
  --name methylkit-cx \
  --file "${repo_dir}/environment.yml"
