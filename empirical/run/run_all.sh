#!/usr/bin/env bash
# Run all 12 dataset x family jobs on ONE node. The four +T (MAST) jobs do the
# most work (the ruminant +T took 18 h), so they get most of the cores; the +R
# and +H jobs share the remainder. CPUs used at once <= T_JOBS x T_CORES + OTHER_JOBS x OTHER_CORES.
#
#   nohup ./run_all.sh > run_all.log 2>&1 &          # defaults: 100 cores
#   T_CORES=30 OTHER_CORES=4 ./run_all.sh             # e.g. on 136 cores
#
# Resumable: rerun the script and finished jobs are skipped.
set -euo pipefail
cd "$(dirname "$0")"

T_JOBS=${T_JOBS:-4}          # run all four +T jobs at once
T_CORES=${T_CORES:-20}       # 4 x 20 = 80 cores
OTHER_JOBS=${OTHER_JOBS:-4}  # +R / +H jobs at once
OTHER_CORES=${OTHER_CORES:-5}  # 4 x 5 = 20 cores
mkdir -p logs

Rscript jobs.R > jobs.txt
echo "$(wc -l < jobs.txt) jobs to run"

run_set() {   # $1 = jobs at once, $2 = cores per job; reads "<ds> <fam>" lines
  xargs -P "$1" -L 1 bash -c \
    'Rscript run_one.R "$0" "$1" '"$2"' > "logs/$0_$1.log" 2>&1 \
       || echo "FAILED $0 $1 (see logs/$0_$1.log)"'
}

grep ' T$'  jobs.txt | run_set "$T_JOBS" "$T_CORES" &
grep -v ' T$' jobs.txt | run_set "$OTHER_JOBS" "$OTHER_CORES" &
wait

Rscript merge.R
