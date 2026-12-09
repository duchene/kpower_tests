#!/usr/bin/env bash
# SLURM alternative to run_all.sh: one array task per dataset x family.
#
#   Rscript jobs.R > jobs.txt
#   sbatch --array=1-$(wc -l < jobs.txt) slurm_array.sh
#   # ...when all tasks finish:
#   Rscript merge.R
#
# The +T tasks dominate (days, not hours); the four +T tasks are the first
# four lines of jobs.txt. To give them more cores than the rest, submit them
# separately, e.g.
#   sbatch --array=1-4  --cpus-per-task=20 slurm_array.sh
#   sbatch --array=5-12 --cpus-per-task=5  --time=24:00:00 slurm_array.sh
# Adjust partition / account / memory for your cluster.
#SBATCH --job-name=kpower_emp
#SBATCH --cpus-per-task=20
#SBATCH --mem=32G
#SBATCH --time=7-00:00:00
#SBATCH --output=logs/%x_%A_%a.log
##SBATCH --partition=<partition>
##SBATCH --account=<account>
set -euo pipefail
cd "${SLURM_SUBMIT_DIR:-$(dirname "$0")}"
mkdir -p logs
# module load R iqtree/3.1.4              # if your cluster uses modules

read -r DS FAM < <(sed -n "${SLURM_ARRAY_TASK_ID}p" jobs.txt)
Rscript run_one.R "$DS" "$FAM" "${SLURM_CPUS_PER_TASK}"
