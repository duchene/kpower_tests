#!/bin/bash
#SBATCH --account=DeiC-KU-L04
#SBATCH --job-name=kpower_sim_merge
#SBATCH --cpus-per-task=1
#SBATCH --mem=4G
#SBATCH --time=02:00:00
#SBATCH --partition=normal,short
#SBATCH --output=logs/%x_%j.out
set -euo pipefail
cd "${SLURM_SUBMIT_DIR:-$(dirname "$0")}"      # the simulation/ folder
source env_genomedk.sh
rk3 Rscript merge.R
