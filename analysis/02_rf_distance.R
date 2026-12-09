# Step 2: Robinson-Foulds distance of the estimated tree to the true tree
#
# One row per simulated alignment (scenario x length x rep).
#
#   rf        +R, +H: the single-tree ML fit (GTR, K = 1) against the shared
#             20-taxon tree every scenario was simulated on
#             (simulation/test_tree.nwk).
#             +T: the highest-weighted MAST tree (line 1 of
#             survey_T_linked/mast_tree_sets/trees_K2.newick, ranked by the
#             K_max MAST fit's tree weights) against its NEAREST true class
#             tree (rep_NN/class_<k>_tree.nwk). Class weights are equal, so the
#             top tree is as likely to be an NNI class as the base tree.
#   rf_sel    +R, +H only: the tree from the within-family BIC-selected fit
#             (survey_<fam>_linked/empirical/empirical_K<K_best>), with K_best
#             from summary.csv, against the true tree. This is the +R/+H value
#             plotted in the heatmaps (04). NA for +T, where rf is already a
#             mixture-fit tree, and for the 80 reps whose per-K treefiles were
#             not kept (+R/+H at L = 9000, reps 1-10).
#   tl_ratio  estimated / true total tree length of the K = 1 ML tree (every
#             family keeps the base tree's total length, so the base length is
#             the true value for all scenarios).
#
# RF is the symmetric difference from phangorn::treedist() (unnormalised;
# maximum for 20 unrooted taxa = 2 * (20 - 3) = 34).
#
# Input : <SIM_RESULTS>/<scenario>/rep_NN/{survey_runs/, survey_result.rds,
#         class_<k>_tree.nwk}, data/simulation/summary.csv
# Output: data/simulation/rf_dist.csv

suppressMessages({library(ape); library(phangorn)})

source(file.path(local({
  f <- sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE))
  if (length(f)) dirname(normalizePath(f)) else getwd()
}), "00_paths.R"))
need_sim_results()

true_tree <- read.tree(TEST_TREE)
TL_TRUE   <- sum(true_tree$edge.length)

est_files <- Sys.glob(file.path(SIM_RESULTS, "[RHT]_K*", "rep_*", "survey_runs",
  "survey_R_linked", "empirical", "empirical_K1", "empirical_K1.treefile"))
if (length(est_files) == 0) stop("No empirical_K1 treefiles found under ", SIM_RESULTS)

#' RF of the highest-weighted MAST tree to its nearest true class tree
mast_top_rf <- function(rep_dir) {
  top_file <- file.path(rep_dir, "survey_runs", "survey_T_linked",
                        "mast_tree_sets", "trees_K2.newick")
  # Where the tree-set file was not kept, survey_result.rds holds the ranked
  # candidate trees; its first is the same tree as line 1 of trees_K2.newick.
  top_nwk <- if (file.exists(top_file)) readLines(top_file, n = 1) else {
    rds <- file.path(rep_dir, "survey_result.rds")
    m <- if (file.exists(rds)) readRDS(rds)$families[["+T"]]$mast_ctx
    if (is.null(m)) return(NA_real_)
    m$all_trees[m$ranked[1]]
  }
  top <- read.tree(text = top_nwk)
  cls <- Sys.glob(file.path(rep_dir, "class_*_tree.nwk"))
  if (!length(cls)) return(NA_real_)
  min(vapply(cls, function(cf)
    unname(treedist(read.tree(cf), top)["symmetric.difference"]), numeric(1)))
}

#' RF of the tree from the within-family BIC-selected fit (+R, +H) to the true tree
summ <- read.csv(file.path(SIM_DATA, "summary.csv"), stringsAsFactors = FALSE)
selected_rf <- function(rep_dir, scn) {
  fam <- substr(scn, 1, 1)
  if (!fam %in% c("R", "H")) return(NA_real_)
  rep <- as.integer(sub("rep_", "", basename(rep_dir)))
  K   <- summ[[paste0(fam, "_K")]][summ$scenario == scn & summ$rep == rep]
  if (length(K) != 1 || is.na(K)) return(NA_real_)
  lab <- sprintf("empirical_K%d", K)
  f <- file.path(rep_dir, "survey_runs", sprintf("survey_%s_linked", fam),
                 "empirical", lab, paste0(lab, ".treefile"))
  if (!file.exists(f)) return(NA_real_)
  tr <- read.tree(f)
  # A +H treefile holds the shared topology first, then one copy per class.
  if (inherits(tr, "multiPhylo")) tr <- tr[[1]]
  unname(treedist(true_tree, tr)["symmetric.difference"])
}

# +T reps without a K = 1 treefile still have their top MAST tree in
# survey_result.rds: rf is computed, tl_ratio is NA.
rep_dirs <- sub("/survey_runs/.*", "", est_files)
t_only   <- setdiff(dirname(Sys.glob(file.path(SIM_RESULTS, "T_K*", "rep_*",
                                               "survey_result.rds"))), rep_dirs)
if (length(t_only))
  message(sprintf("%d +T rep(s) without a K = 1 treefile: RF from survey_result.rds, tl_ratio NA.",
                  length(t_only)))
jobs <- data.frame(rep_dir = c(rep_dirs, t_only),
                   est     = c(est_files, rep(NA_character_, length(t_only))))

rf <- do.call(rbind, lapply(seq_len(nrow(jobs)), function(i) {
  rep_dir <- jobs$rep_dir[i]
  scn <- basename(dirname(rep_dir))
  est <- if (is.na(jobs$est[i])) NULL else read.tree(jobs$est[i])
  rf_val <- if (startsWith(scn, "T_")) mast_top_rf(rep_dir)
            else unname(treedist(true_tree, est)["symmetric.difference"])
  data.frame(
    scenario   = scn,
    rep        = as.integer(sub("rep_", "", basename(rep_dir))),
    true_type  = paste0("+", substr(scn, 1, 1)),
    true_K     = as.integer(sub("^[RHT]_K([0-9]+)_.*", "\\1", scn)),
    tag        = sub("^[RHT]_K[0-9]+_([a-z]+)_L.*", "\\1", scn),
    seq_length = as.integer(sub(".*_L([0-9]+)$", "\\1", scn)),
    rf         = rf_val,
    rf_sel     = selected_rf(rep_dir, scn),
    tl_ratio   = if (is.null(est)) NA_real_ else sum(est$edge.length) / TL_TRUE
  )
}))
write.csv(rf, file.path(SIM_DATA, "rf_dist.csv"), row.names = FALSE)
message(sprintf("Wrote data/simulation/rf_dist.csv (%d reps, %d scenarios).",
                nrow(rf), length(unique(rf$scenario))))
