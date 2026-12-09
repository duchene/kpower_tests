#!/usr/bin/env bash
# Unpack the reps 11-100 HPC archives in results_r100_sims/ into the layout the
# figure scripts read:  results_r100_sims/<scenario>/rep_NN/  +  summary.csv
#
#   ./unpack_r100.sh                      # every reps11-100_L*.tar present
#   ./unpack_r100.sh 100 300              # only these lengths
#   WITH_BOOT_TREES=1 ./unpack_r100.sh    # also the bootstrap-fit treefiles
#
# Each reps11-100_L<length>.tar holds results/<scenario>/rep_NN.tar.gz, and each
# rep archive holds 9,010 files. Only what the figure scripts read is extracted
# (about 30 files per rep): survey_result.rds, class trees, sim_params.txt,
# summary_row.csv, and the empirical .treefile / MAST .newick under
# survey_runs/. Skipped, and left in the archives:
#   - sim.phy (the alignment) and IQ-TREE checkpoints.
#   - sim_fits/ and mast_sim_fits/ (bootstrap fits, about 3,500 tree files per
#     rep). Only 09_tree_metrics.R reads them, for its faint bootstrap lines.
#     WITH_BOOT_TREES=1 extracts them: about 23 million small files, each in
#     its own directory (roughly 180 GB on disk) over all six lengths.
#   - .iqtree and .log files, which no figure script reads.
#
# An archive is unpacked only once its SHA256SUMS entry verifies, so a tar that
# is still being copied is skipped. Reruns skip reps already unpacked.

set -u
HERE="$(cd "$(dirname "$0")" && pwd)"
DEST="${R100_DIR:-$HERE/results_r100_sims}"

# --- Member mode: tar pipes one rep_NN.tar.gz to us on stdin -----------------
if [ "${1:-}" = "--member" ]; then
  case "$TAR_FILENAME" in
    */rep_*.tar.gz) ;;
    *) cat > /dev/null; exit 0 ;;
  esac
  scen=$(basename "$(dirname "$TAR_FILENAME")")
  rep=$(basename "$TAR_FILENAME" .tar.gz)
  if [ -f "$DEST/$scen/$rep/.unpacked" ]; then cat > /dev/null; exit 0; fi
  mkdir -p "$DEST/$scen"
  # Everything except what no figure script reads. Exclusions only, so tar's
  # exit status is clean unless the rep archive itself is damaged.
  excl=(--exclude='*.iqtree' --exclude='*.log' --exclude='*.phy' --exclude='*.ckp.gz')
  [ "${WITH_BOOT_TREES:-0}" = "1" ] ||
    excl+=(--exclude='*/sim_fits/*' --exclude='*/mast_sim_fits/*')
  if tar xzf - -C "$DEST/$scen" "${excl[@]}" 2> /dev/null &&
     [ -f "$DEST/$scen/$rep/survey_result.rds" ]; then
    touch "$DEST/$scen/$rep/.unpacked"
  else
    rm -rf "${DEST:?}/$scen/$rep"
    echo "  FAILED to unpack $TAR_FILENAME (damaged or no survey_result.rds)" >&2
  fi
  exit 0
fi

# --- Main ----------------------------------------------------------------------
cd "$DEST" || { echo "No such directory: $DEST"; exit 1; }
export R100_DIR="$DEST"

verified() {   # archive name -> 0 if its SHA256SUMS entry checks out
  [ "${SKIP_SHA:-0}" = "1" ] && return 0
  grep -q "  $1\$" SHA256SUMS 2> /dev/null || { echo "  $1: not in SHA256SUMS"; return 1; }
  grep "  $1\$" SHA256SUMS | sha256sum -c --status
}

if [ $# -gt 0 ]; then
  tars=(); for L in "$@"; do tars+=("reps11-100_L${L}.tar"); done
else
  tars=(reps11-100_L*.tar)
fi

for t in "${tars[@]}"; do
  [ -f "$t" ] || { echo "$t: not here yet"; continue; }
  if [ -f ".done_${t%.tar}" ]; then echo "$t: already unpacked"; continue; fi
  echo "$t: verifying checksum ..."
  if ! verified "$t"; then
    echo "  checksum does not match (still copying?) -- skipped"
    continue
  fi
  echo "  unpacking ..."
  scratch=$(mktemp -d "$DEST/.unpack_tmp.XXXXXX")
  if tar xf "$t" -C "$scratch" --to-command="$HERE/$(basename "$0") --member"; then
    touch ".done_${t%.tar}"
  else
    echo "  tar reported errors for $t"
  fi
  rm -rf "$scratch"
  L="${t#reps11-100_}"; L="${L%.tar}"
  echo "  $(find . -mindepth 3 -maxdepth 3 -path "./*_${L}/rep_*/.unpacked" | wc -l) reps unpacked at $L"
done

# summary.csv = reps 1-100 as merged on the HPC (merge.R, summary_all_reps.csv)
code="reps11-100_code_logs_summaries.tar.gz"
if [ ! -f summary.csv ] && [ -f "$code" ] && verified "$code"; then
  tar xzOf "$code" hpc_sim_reps100/results/summary_all_reps.csv > summary.csv
  echo "summary.csv: $(($(wc -l < summary.csv) - 1)) rows (reps 1-100, from summary_all_reps.csv)"
fi
