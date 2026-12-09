#!/usr/bin/env bash
# Submit the unfinished reps for the given lengths as Slurm arrays, then a merge.
# Written for the GenomeDK cluster: edit the #SBATCH account / partitions here
# and in task.sh, and the paths in env_genomedk.sh, for another system.
#   ./submit.sh 100,300,1000,3000
#   ./submit.sh 6000,9000
#   MAX_RUNNING=300 ./submit.sh ...    # concurrent tasks per array (x 10 CPUs)
# L100-1000: several reps per task on 5 CPUs; L3000: one rep per task on
# 10 CPUs; both 12 h limit, normal + short partitions. L6000/L9000: one rep
# per task, 10 CPUs, 3 days, 24 GB, normal only.
# Resumable: rerun and finished units are skipped. Don't edit the R scripts or
# task.sh while tasks are running.
set -euo pipefail
cd "$(dirname "$0")"
LENGTHS=${1:?usage: ./submit.sh <lengths, e.g. 100,300,1000,3000>}
MAX_RUNNING=${MAX_RUNNING:-200}
source env_genomedk.sh
mkdir -p logs jobs
PREFIX=jobs/jobs_$(date +%Y%m%d_%H%M%S)
rk3 Rscript jobs.R "$PREFIX" "$LENGTHS"
DEPS=""
N=$(grep -c . "${PREFIX}_small.txt" || true)
if [ "$N" -gt 0 ]; then
  A=$(sbatch --parsable --array=1-${N}%${MAX_RUNNING} --cpus-per-task=5 --mem=8G \
        --export=ALL,JOBS_FILE=${PREFIX}_small.txt task.sh)
  DEPS="$DEPS:$A"; echo "small: $N tasks (5 CPUs), array $A"
fi
N=$(grep -c . "${PREFIX}_short.txt" || true)
if [ "$N" -gt 0 ]; then
  A=$(sbatch --parsable --array=1-${N}%${MAX_RUNNING} \
        --export=ALL,JOBS_FILE=${PREFIX}_short.txt task.sh)
  DEPS="$DEPS:$A"; echo "short: $N tasks (10 CPUs), array $A"
fi
N=$(grep -c . "${PREFIX}_long.txt" || true)
if [ "$N" -gt 0 ]; then
  A=$(sbatch --parsable --array=1-${N}%${MAX_RUNNING} --job-name=kpower_simL \
        --time=3-00:00:00 --mem=24G --partition=normal \
        --export=ALL,JOBS_FILE=${PREFIX}_long.txt task.sh)
  DEPS="$DEPS:$A"; echo "long: $N tasks (10 CPUs), array $A"
fi
if [ -z "$DEPS" ]; then echo "Nothing to run; sbatch merge.sbatch to re-merge"; exit 0; fi
M=$(sbatch --parsable --dependency=afterany$DEPS merge.sbatch)
echo "merge $M (after all tasks)"
