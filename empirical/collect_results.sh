#!/usr/bin/env bash
# Copy the part of the empirical run output that the analysis scripts read from
# empirical/run/results/ (about 1.4 GB, not in git) into data/empirical/ (a few
# MB, tracked), keeping the run's own folder layout.
#
#   ./collect_results.sh
#   SCRUB_NAME=<user> ./collect_results.sh   also replace that user name in the
#                                            paths the copied files record
#
#   <dataset>_survey.rds, comparison_all.csv   every figure and table
#   <dataset>/family_<X>/...                   gene maps (analysis/08) only:
#       survey_comparison.csv                  K_best per family
#       +T K_best fit: .iqtree (tree weights) and .siteprob (site posteriors),
#           its tree set, and the per-window candidate trees
#       +H K_best fit: .iqtree and .siteprob
#       +R K_best fit: .iqtree and .treefile (IQ-TREE writes no site
#           posteriors for it; 08 re-evaluates the fit to get them)
set -euo pipefail
cd "$(dirname "$0")/.."
SRC=empirical/run/results
DST=data/empirical
[ -d "$SRC" ] || { echo "No $SRC: run the surveys or unpack the raw results first."; exit 1; }
mkdir -p "$DST"

cp "$SRC"/{rum,hbv,ebola,marburg}_survey.rds "$SRC"/comparison_all.csv "$DST"/

kbest() { awk -F, 'NR==1{for(i=1;i<=NF;i++){gsub(/"/,"",$i); if($i=="K_best")c=i}} NR==2{print $c}' "$1"; }
keep()  { mkdir -p "$DST/$(dirname "$1")"; cp "$SRC/$1" "$DST/$1"; }

for ds in hbv marburg; do       # the two data sets with a gene map
  for f in T H R; do keep "$ds/family_$f/survey_comparison.csv"; done
  kT=$(kbest "$SRC/$ds/family_T/survey_comparison.csv")
  kH=$(kbest "$SRC/$ds/family_H/survey_comparison.csv")
  kR=$(kbest "$SRC/$ds/family_R/survey_comparison.csv")
  mast=$ds/family_T/survey_runs/survey_T_linked
  keep "$mast/mast_fits/empirical_K$kT/empirical_K$kT.iqtree"
  keep "$mast/mast_fits/empirical_K$kT/empirical_K$kT.siteprob"
  keep "$mast/mast_tree_sets/trees_K$kT.newick"
  for w in "$SRC/$mast"/window_trees/window_*/window_*.treefile; do keep "${w#"$SRC"/}"; done
  h=$ds/family_H/survey_runs/survey_H_linked/empirical/empirical_K$kH/empirical_K$kH
  keep "$h.iqtree"; keep "$h.siteprob"
  r=$ds/family_R/survey_runs/survey_R_linked/empirical/empirical_K$kR/empirical_K$kR
  keep "$r.iqtree"; keep "$r.treefile"
  echo "$ds: K_best +T $kT, +H $kH, +R $kR"
done
du -sh "$DST"

if [ -n "${SCRUB_NAME:-}" ]; then python3 zenodo/scrub.py "$SCRUB_NAME" "$DST"; fi
