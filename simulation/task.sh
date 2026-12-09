#!/usr/bin/env bash
# One array task = one line of $JOBS_FILE (set by submit.sh): a list of units
# scenario:length:rep, run one after the other. Per unit: simulate the
# alignment and run the survey entirely in node-local $TMPDIR, then write ONE
# file to the project: results/<scenario>_L<length>/rep_NN.tar.gz holding
#   rep_NN/{sim.phy, sim_params.txt, class_k_tree.nwk, survey_result.rds, summary_row.csv}
#   rep_NN/survey_runs/  slim: *.treefile *.iqtree *.log *.newick only
#                        (drops .siteprob, bootstrap .phy, .ckp.gz, .mldist, .bionj)
# The archive is written under a temporary name and renamed once verified, so
# its presence marks the unit done; finished units are skipped on resubmit.
# #SBATCH defaults below are for the short tasks; submit.sh overrides time,
# memory and partition for L6000/L9000.
#SBATCH --account=DeiC-KU-L04
#SBATCH --job-name=kpower_sim
#SBATCH --cpus-per-task=10
#SBATCH --mem=16G
#SBATCH --time=12:00:00
#SBATCH --partition=normal,short
#SBATCH --output=logs/%x_%A_%a.log
set -uo pipefail
cd "${SLURM_SUBMIT_DIR:-$(dirname "$0")}"      # the simulation/ folder
source env_genomedk.sh
: "${TMPDIR:?node-local TMPDIR not set}"
LINE=$(sed -n "${SLURM_ARRAY_TASK_ID}p" "$JOBS_FILE")
echo "task ${SLURM_ARRAY_TASK_ID} on $(hostname), ${SLURM_CPUS_PER_TASK} cpus: $(wc -w <<< "$LINE") units"

fail=0
for unit in $LINE; do
  IFS=: read -r SCEN L REP <<< "$unit"
  LABEL=${SCEN}_L${L}
  RN=$(printf 'rep_%02d' "$REP")
  OUT=results/$LABEL/$RN.tar.gz
  [ -f "$OUT" ] && { echo "skip $unit (done)"; continue; }
  W=$TMPDIR/u; rm -rf "$W" "$TMPDIR/pack"; mkdir -p "$W"
  rk3 Rscript run_unit.R "$SCEN" "$L" "$REP" "$SLURM_CPUS_PER_TASK" "$W"
  if [ ! -f "$W/rep/summary_row.csv" ]; then
    echo "FAILED $unit"; fail=$((fail + 1)); continue
  fi
  P=$TMPDIR/pack/$RN; mkdir -p "$P"
  mv "$W"/rep/* "$P"/
  (cd "$W" && find survey_runs -type f \( -name '*.treefile' -o -name '*.iqtree' \
       -o -name '*.log' -o -name '*.newick' \) > "$TMPDIR/keep.txt" \
     && tar cf - -T "$TMPDIR/keep.txt") | tar xf - -C "$P"
  mkdir -p "results/$LABEL"
  tar czf "$OUT.tmp" -C "$TMPDIR/pack" "$RN" \
    && tar tzf "$OUT.tmp" > /dev/null \
    && mv "$OUT.tmp" "$OUT" \
    && echo "packed $unit: $(du -h "$OUT" | cut -f1)" \
    || { echo "PACK FAILED $unit"; rm -f "$OUT.tmp"; fail=$((fail + 1)); }
  rm -rf "$W" "$TMPDIR/pack"
done
echo "task ${SLURM_ARRAY_TASK_ID} finished, $fail failed unit(s)"
exit $(( fail > 0 ))
