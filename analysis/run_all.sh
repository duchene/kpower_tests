#!/usr/bin/env bash
# Rebuild every figure and table of the paper.
#
#   analysis/run_all.sh            # figures and tables from the tracked data/
#   analysis/run_all.sh extract    # first rebuild data/simulation/*.csv from the
#                                  # raw simulation results (01-03), then the rest
#   analysis/run_all.sh 04 05      # only these steps
#
# The extraction steps 01-03 need the raw results (README.md, "Raw results")
# under simulation/results/ or $KPOWER_SIM_RESULTS; they take about 20 minutes
# each. Everything else reads data/ and takes a few minutes in total.
# Logs go to analysis/logs/. A failed step does not stop the rest.

set -u
cd "$(dirname "$0")/.." || exit 1
LOG_DIR=analysis/logs
mkdir -p "$LOG_DIR"

STEPS=(04 05 06 07 08 09 10)
if [ "${1:-}" = "extract" ]; then STEPS=(01 02 03 "${STEPS[@]}"); shift; fi
[ $# -gt 0 ] && STEPS=("$@")

failed=()
run() {   # run <label> [VAR=value ...] <script> [args ...]
  local label=$1; shift
  printf '%-44s ' "$label"
  if env "$@" > "$LOG_DIR/$label.log" 2>&1; then echo ok
  else echo "FAILED  (see $LOG_DIR/$label.log)"; tail -n 3 "$LOG_DIR/$label.log" | sed 's/^/    /'; failed+=("$label")
  fi
}

for n in "${STEPS[@]}"; do
  case $n in
    01) run 01_recovery_by_ic       Rscript analysis/01_recovery_by_ic.R ;;
    02) run 02_rf_distance          Rscript analysis/02_rf_distance.R ;;
    03) run 03_reported_power       Rscript analysis/03_reported_power.R ;;
    04) run 04_abc_heatmaps         Rscript analysis/04_abc_heatmaps.R ;;
    05) run 05_ic_heatmaps          Rscript analysis/05_ic_heatmaps.R ;;
    06) run 06_power_vs_evidence    Rscript analysis/06_power_vs_evidence.R ;;
    07) run 07_empirical_ic_rank    Rscript analysis/07_empirical_ic_rank.R BIC AIC AICc
        # AIC drawn again as model selection only: the bootstrap replicates
        # were simulated from the BIC-selected model (see the script header).
        run 07_empirical_ic_rank_AIC_selection \
                                    Rscript analysis/07_empirical_ic_rank.R AIC --selection-only ;;
    08) for d in hbv marburg; do
          run 08_gene_map_$d           Rscript analysis/08_gene_map.R $d
          run 08_gene_map_${d}_nosmooth KPOWER_SMOOTH=1 Rscript analysis/08_gene_map.R $d
        done ;;
    09) run 09_gene_map_combined          Rscript analysis/09_gene_map_combined.R
        run 09_gene_map_combined_nosmooth KPOWER_SMOOTH=1 Rscript analysis/09_gene_map_combined.R ;;
    10) run 10_summary_tables       Rscript analysis/10_summary_tables.R ;;
    *)  echo "No step numbered $n"; failed+=("$n") ;;
  esac
done

echo
if [ ${#failed[@]} -eq 0 ]; then echo "Done: figures/ and tables/ are up to date."
else echo "Failed: ${failed[*]}"; exit 1
fi
