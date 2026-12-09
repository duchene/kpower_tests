#!/usr/bin/env bash
# Put the raw results downloaded from Zenodo where the scripts expect them.
#
#   zenodo/unpack.sh <folder with the downloaded archives>
#
#   simulation_<scenario>.tar.gz  ->  simulation/results/<scenario>_L<length>/rep_NN/
#                                     (the as-run code archive is left as it is)
#   empirical_results.tar.gz      ->  empirical/run/results/
#
# About 5.5 GB (simulation) and 1.4 GB (empirical) once unpacked. Set
# KPOWER_SIM_RESULTS to unpack the simulation results somewhere else, and keep
# it set when running analysis/01-03. Either part can be downloaded on its own.
set -euo pipefail
[ $# -eq 1 ] || { echo "usage: zenodo/unpack.sh <folder with the downloaded archives>"; exit 1; }
SRC=$(cd "$1" && pwd)
cd "$(dirname "$0")/.."

if [ -f "$SRC/SHA256SUMS" ]; then
  ( cd "$SRC" && sha256sum --check --ignore-missing --quiet SHA256SUMS ) && echo "checksums ok"
fi

SIM=${KPOWER_SIM_RESULTS:-simulation/results}
if ls "$SRC"/simulation_[RHT]_K*.tar.gz > /dev/null 2>&1; then
  mkdir -p "$SIM"
  for f in "$SRC"/simulation_[RHT]_K*.tar.gz; do
    tar -xzf "$f" -C "$SIM"
    echo "unpacked $(basename "$f")"
  done
  echo "$(find -L "$SIM" -mindepth 3 -maxdepth 3 -name survey_result.rds | wc -l) of 7200 simulation replicates in $SIM"
fi

if [ -f "$SRC/empirical_results.tar.gz" ]; then
  tar -xzf "$SRC/empirical_results.tar.gz" -C empirical/run
  echo "unpacked empirical_results.tar.gz into empirical/run/results/"
fi
