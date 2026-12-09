#!/usr/bin/env bash
# Run the figure scripts (03-16) against one results directory.
#
#   ./run_figures.sh                       # results_r100_sims, every figure
#   ./run_figures.sh results_B50           # another results directory
#   ./run_figures.sh results_r100_sims 03 04 14   # only these scripts
#   CHECK_ONLY=1 ./run_figures.sh          # just report what the directory holds
#
# Each script reads KPOWER_RESULTS_DIR and writes its figures and caches into
# that directory, so nothing under results/ is touched. Logs go to
# logs_figs/<results dir>/. A failed script does not stop the rest; scripts
# that depend on its CSV then fail with their own "run NN first" message.

set -u
cd "$(dirname "$0")" || exit 1

DIR="${1:-results_r100_sims}"
[ $# -gt 0 ] && shift
DIR="${DIR%/}"

# Dependency order: 13/15/16 read the CSVs written by 03, 11 and 14.
ORDER=(03 04 05 06 07 08 09 10 11 12 14 13 15 16)
[ $# -gt 0 ] && ORDER=("$@")

# --- What is in the directory ------------------------------------------------
[ -d "$DIR" ] || { echo "No such directory: $DIR"; exit 1; }

count() { find -L "$DIR" -mindepth 2 -maxdepth 3 "$@" 2>/dev/null | wc -l; }
n_scen=$(find -L "$DIR" -mindepth 1 -maxdepth 1 -type d -name '[RHT]_K*' | wc -l)
n_rep=$(find -L "$DIR" -mindepth 2 -maxdepth 2 -type d -path '*/[RHT]_K*/rep_*' | wc -l)
n_rds=$(count -path '*/rep_*/survey_result.rds')
n_runs=$(count -type d -path '*/rep_*/survey_runs')
n_tar=$(count -path '*/rep_*/survey_runs.tar.gz')

echo "Results directory: $DIR"
echo "  scenarios: $n_scen   reps: $n_rep"
echo "  reps with survey_result.rds: $n_rds   (03 AIC/AICc, 05, 10, 12, 14)"
echo "  reps with survey_runs/:      $n_runs   (06, 07, 08, 09, 11)"
[ "$n_tar" -gt 0 ] && [ "$n_runs" -lt "$n_tar" ] &&
  echo "  NOTE: $n_tar rep(s) have survey_runs.tar.gz; unpack them for 06-09 and 11."

if [ ! -f "$DIR/summary.csv" ]; then
  echo "  MISSING: $DIR/summary.csv (03, 04, 05, 07, 08 need it)."
  others=$(ls "$DIR"/summary*.csv 2>/dev/null)
  [ -n "$others" ] && echo "  Found instead: $others"
  exit 1
fi
echo "  summary.csv rows: $(($(wc -l < "$DIR/summary.csv") - 1))"

[ "${CHECK_ONLY:-0}" = "1" ] && exit 0

# --- Run -----------------------------------------------------------------------
export KPOWER_RESULTS_DIR="$DIR"
LOG_DIR="logs_figs/$(basename "$DIR")"
mkdir -p "$LOG_DIR"

failed=()
for n in "${ORDER[@]}"; do
  script=$(ls "${n}"_*.R 2>/dev/null | head -1)
  [ -n "$script" ] || { echo "No script numbered $n"; failed+=("$n"); continue; }
  log="$LOG_DIR/${script%.R}.log"
  printf '%-32s ' "$script"
  if Rscript "$script" > "$log" 2>&1; then
    echo "ok"
  else
    echo "FAILED  (see $log)"
    tail -n 3 "$log" | sed 's/^/    /'
    failed+=("$script")
  fi
done

echo
if [ ${#failed[@]} -eq 0 ]; then
  echo "All figures written to $DIR/"
else
  echo "Failed: ${failed[*]}"
  exit 1
fi
