#!/usr/bin/env bash
# Build the archives of raw results (README.md, "Raw results"); unpack.sh puts
# them back. The simulated alignments alone are packed for the repository by
# simulation/pack_alignments.py.
#
#   zenodo/pack.sh [output dir]        (default: zenodo/archives/, not tracked)
#   SCRUB_NAME=<user> zenodo/pack.sh   also replace that user name, which the
#                                      cluster paths in reports, logs and
#                                      survey objects contain (zenodo/scrub.py)
#
#   simulation_<scenario>.tar.gz   12 archives, one per scenario, each holding
#       <scenario>_L<length>/rep_NN/ for the six lengths and 100 replicates:
#       sim.phy (the simulated alignment), sim_params.txt,
#       class_<k>_tree.nwk (+H/+T), survey_result.rds (the kpower_survey()
#       object, with the IC of every fit and bootstrap refit) and survey_runs/
#       (tree files of the fits to the simulated alignment, MAST candidate
#       trees and tree sets). IQ-TREE reports and logs of the individual fits
#       are not included.
#   simulation_reps11-100_code_logs_as_run.tar.gz
#       the scripts, job lists and logs of replicates 11-100 exactly as run on
#       the cluster (copied if it is in the simulation results folder).
#   empirical_results.tar.gz       empirical/run/results/: the four surveys;
#       each family's complete IQ-TREE working folder is survey_runs.tar.gz.
#   SHA256SUMS
#
# Reads simulation/results/ (or $KPOWER_SIM_RESULTS) and empirical/run/results/.
set -euo pipefail
cd "$(dirname "$0")/.."
OUT=${1:-zenodo/archives}
mkdir -p "$OUT"
OUT=$(cd "$OUT" && pwd)
SIM=$(cd -P "${KPOWER_SIM_RESULTS:-simulation/results}" && pwd)
EMP=$(cd -P empirical/run/results && pwd)

for scen in {R,H,T}_K{2,3}_{sep,close}; do
  n=$(find "$SIM"/${scen}_L*/rep_* -maxdepth 1 -name survey_result.rds | wc -l)
  [ "$n" -eq 600 ] || { echo "$scen: $n of 600 replicates found under $SIM"; exit 1; }
  ( cd "$SIM" && find ${scen}_L* -mindepth 2 -type f -path '*/rep_*/*' ! -name '.unpacked' -print0 |
      LC_ALL=C sort -z | tar --null -T - -czf "$OUT/simulation_$scen.tar.gz" )
  echo "simulation_$scen.tar.gz  ($n replicates)"
done

tar -C "$(dirname "$EMP")" -czf "$OUT/empirical_results.tar.gz" "$(basename "$EMP")"
echo "empirical_results.tar.gz"

ASRUN="$SIM/reps11-100_code_logs_summaries.tar.gz"
if [ -f "$ASRUN" ]; then
  cp "$ASRUN" "$OUT/simulation_reps11-100_code_logs_as_run.tar.gz"
  echo "simulation_reps11-100_code_logs_as_run.tar.gz"
fi

if [ -n "${SCRUB_NAME:-}" ]; then
  python3 zenodo/scrub.py "$SCRUB_NAME" "$OUT"/simulation_*.tar.gz "$OUT"/empirical_results.tar.gz
  python3 zenodo/scrub.py --check "$SCRUB_NAME" "$OUT"/simulation_*.tar.gz "$OUT"/empirical_results.tar.gz
fi

echo "$(find "$SIM" -mindepth 3 -maxdepth 3 -name sim.phy | wc -l) of 7200 replicates have their alignment (sim.phy)"
( cd "$OUT" && sha256sum simulation_*.tar.gz empirical_results.tar.gz > SHA256SUMS )
du -sh "$OUT"
