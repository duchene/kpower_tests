# kpower simulation tests -- Step 11: RF distance heatmap
#
# For every (scenario, rep), the Robinson-Foulds distance between
#   ESTIMATED tree -- the single-tree ML fit (GTR, empirical K=1) on the
#                     simulated alignment, from results/<scenario>/rep_<NN>/
#                     survey_runs/survey_R_linked/empirical/empirical_K1/.
#                     NOT alignments/.../sim.phy.treefile: that is a side
#                     product of kpower's AliSim step and its model (+R/+H at
#                     K_best) depends on whichever family simulated last.
#   TRUE tree      -- alignments/test_tree.nwk, the shared 20-taxon base tree
#                     every scenario was simulated on (for +T it is class 1;
#                     the other classes are NNI moves away from it)
# For +T scenarios the RF instead compares the highest-weighted MAST tree
# (line 1 of survey_T_linked/mast_tree_sets/trees_K2.newick, ranked by the
# K_max MAST fit's tree weights) against its NEAREST true class tree
# (alignments/<scenario>/rep_<NN>/class_<k>_tree.nwk). Class weights are equal,
# so the top tree is as likely to be an NNI class as the base tree. tl_ratio
# for +T still uses the K = 1 ML tree, as for the other families.
# RF is computed with phangorn::treedist() (symmetric difference = unnormalised RF;
# max for 20 unrooted taxa = 2 * (20 - 3) = 34), and the tree-length ratio
#   tl_ratio = estimated total tree length / true total tree length
# (< 1 = branch lengths underestimated, > 1 = overestimated). The true length
# is constant, so the mean of this ratio over reps is exactly the mean
# estimated length / true length. Every family
# keeps the base tree's total length (+H classes are rescaled to it in
# heterotachy_tree()), so the base length is the true value for all scenarios.
# Both are averaged over reps per scenario.
#
# rf_sel (+R and +H only) is the RF between the true tree and the tree from the
# within-family BIC-selected fit: survey_R_linked/empirical/empirical_K<R_K> for
# +R simulations, survey_H_linked/.../empirical_K<H_K> for +H, with R_K / H_K
# from summary.csv. It asks whether fitting the mixture recovers topology that
# the K = 1 tree misses. NA for +T (rf is already a mixture-fit tree there),
# and for reps whose per-K treefiles were not kept (L = 9000 reps 1-10).
#
# Outputs:
#   results/rf_dist.csv         per-rep RF distances (rf, rf_sel) and tree-length ratios
#   results/rf_heatmap.{pdf,svg,png}
#     rows = (family, class), columns = length, fill = mean RF; one panel per K.
#   results/tl_ratio_heatmap.{pdf,svg,png}
#     same layout, fill = mean estimated/true tree length.

suppressMessages({library(ape); library(phangorn); library(ggplot2)})

SCRIPT_DIR <- tryCatch(
  dirname(normalizePath(sys.frame(1)$ofile, mustWork = FALSE)),
  error = function(e) getwd()
)
ALN_DIR  <- file.path(SCRIPT_DIR, "alignments")
OUT_BASE <- local({
  o <- Sys.getenv("KPOWER_RESULTS_DIR", "results")
  if (startsWith(o, "/")) o else file.path(SCRIPT_DIR, o)
})

source(file.path(SCRIPT_DIR, "00_plot_theme.R"))

true_tree <- read.tree(file.path(ALN_DIR, "test_tree.nwk"))
RF_MAX    <- 2 * (Ntip(true_tree) - 3)
TL_TRUE   <- sum(true_tree$edge.length)

est_files <- Sys.glob(file.path(OUT_BASE, "[RHT]_K*", "rep_*", "survey_runs",
  "survey_R_linked", "empirical", "empirical_K1", "empirical_K1.treefile"))
if (length(est_files) == 0)
  stop("No empirical_K1 treefiles found. Run 02_run_kpower_tests.R first.")

#' RF of the highest-weighted MAST tree to its nearest true class tree
mast_top_rf <- function(rep_dir, scn) {
  top_file <- file.path(rep_dir, "survey_runs", "survey_T_linked",
                        "mast_tree_sets", "trees_K2.newick")
  # HPC reruns kept only survey_result.rds; its ranked candidate trees give the
  # same top tree as line 1 of trees_K2.newick.
  top_nwk <- if (file.exists(top_file)) readLines(top_file, n = 1) else {
    rds <- file.path(rep_dir, "survey_result.rds")
    m <- if (file.exists(rds)) readRDS(rds)$families[["+T"]]$mast_ctx
    if (is.null(m)) return(NA_real_)
    m$all_trees[m$ranked[1]]
  }
  top <- read.tree(text = top_nwk)
  # HPC reps (11-100) ship their class trees inside the rep directory.
  cls <- Sys.glob(file.path(rep_dir, "class_*_tree.nwk"))
  if (!length(cls))
    cls <- Sys.glob(file.path(ALN_DIR, scn, basename(rep_dir),
                              "class_*_tree.nwk"))
  # L = 9000 alignments live on the HPC only; they were simulated on the
  # L = 6000 class trees of the same (scenario, rep) (hpc_sim_L9000).
  if (!length(cls))
    cls <- Sys.glob(file.path(ALN_DIR, sub("_L[0-9]+$", "_L6000", scn),
                              basename(rep_dir), "class_*_tree.nwk"))
  if (!length(cls)) return(NA_real_)
  min(vapply(cls, function(cf)
    unname(treedist(read.tree(cf), top)["symmetric.difference"]), numeric(1)))
}

#' RF of the tree from the within-family BIC-selected fit (+R, +H) to the true tree
summ_file <- file.path(OUT_BASE, "summary.csv")
summ <- if (file.exists(summ_file)) read.csv(summ_file, stringsAsFactors = FALSE)
if (is.null(summ)) message("No summary.csv: rf_sel left NA.")
selected_rf <- function(rep_dir, scn) {
  fam <- substr(scn, 1, 1)
  if (is.null(summ) || !fam %in% c("R", "H")) return(NA_real_)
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

# +T reps whose K = 1 treefile was not brought back from the HPC still have
# their top MAST tree in survey_result.rds: RF is computed, tl_ratio is NA.
rep_dirs <- sub("/survey_runs/.*", "", est_files)
t_only   <- setdiff(dirname(Sys.glob(file.path(OUT_BASE, "T_K*", "rep_*",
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
  rf_val <- if (startsWith(scn, "T_")) mast_top_rf(rep_dir, scn)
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
write.csv(rf, file.path(OUT_BASE, "rf_dist.csv"), row.names = FALSE)
message(sprintf("Computed RF for %d trees across %d scenarios.",
                nrow(rf), length(unique(rf$scenario))))

hd <- aggregate(cbind(rf, tl_ratio) ~ scenario + true_type + true_K + tag + seq_length,
                data = rf, FUN = mean)
hd$row_label <- factor(
  paste0(hd$true_type, " ", hd$tag),
  levels = c("+R sep", "+R close", "+H sep", "+H close", "+T sep", "+T close"))

# Mean RF is a non-negative magnitude (lower = better), so it takes the same
# single-hue sequential ramp as the power heatmap.
rf_lim <- c(0, max(hd$rf))
hd$label_ink <- label_ink_for_fill(hd$rf, limits = rf_lim)

p <- ggplot(hd, aes(x = factor(seq_length), y = row_label, fill = rf)) +
  geom_tile(colour = "white", linewidth = 0.6) +
  geom_text(aes(label = sprintf("%.1f", rf), colour = I(label_ink)),
            size = 2.4) +
  facet_wrap(~ paste("K =", true_K), ncol = 1) +
  scale_fill_gradientn(colours = SEQ_COLOURS, limits = rf_lim,
                       name = "Mean RF\ndistance") +
  scale_y_discrete(limits = rev) +
  guides(fill = guide_colourbar(title.position = "top", barwidth = 0.4,
                                barheight = 8, ticks.colour = NA)) +
  fig_labs(x = "Sequence length (sites)", y = NULL,
           title = sprintf("RF distance to true tree (max %d)", RF_MAX),
           subtitle = "+R/+H: K = 1 ML tree; +T: top-weighted MAST tree vs nearest class tree") +
  theme_kpower(grid = "none") +
  theme(axis.ticks = element_blank(),
        legend.position  = "right",
        legend.direction = "vertical",
        legend.key.width = unit(8, "pt"))

save_fig(p, file.path(OUT_BASE, "rf_heatmap.pdf"),
         width = "single", height = 6.0)

# --- Tree-length ratio ------------------------------------------------------
# A ratio with a meaningful centre at 1, so it takes a diverging ramp, on a log2
# scale so that x2 and x0.5 sit equally far from the centre. Limits are
# symmetric in log2 around 0 so white always means "unbiased".
DIV_COLOURS <- c(PALETTE_CLASS[["sep"]], "#F7F7F7", PALETTE_CLASS[["close"]])
tl_half <- max(abs(log2(hd$tl_ratio)))
tl_lim  <- c(-tl_half, tl_half)
hd$tl_ink <- label_ink_for_fill(log2(hd$tl_ratio), colours = DIV_COLOURS,
                                limits = tl_lim)

p_tl <- ggplot(hd, aes(x = factor(seq_length), y = row_label,
                       fill = log2(tl_ratio))) +
  geom_tile(colour = "white", linewidth = 0.6) +
  geom_text(aes(label = sprintf("%.2f", tl_ratio), colour = I(tl_ink)),
            size = 2.4) +
  facet_wrap(~ paste("K =", true_K), ncol = 1) +
  scale_fill_gradientn(colours = DIV_COLOURS, limits = tl_lim,
                       labels = function(x) sprintf("%.2f", 2^x),
                       name = "Mean est. /\ntrue tree\nlength") +
  scale_y_discrete(limits = rev) +
  guides(fill = guide_colourbar(title.position = "top", barwidth = 0.4,
                                barheight = 8, ticks.colour = NA)) +
  fig_labs(x = "Sequence length (sites)", y = NULL,
           title = "Tree length, ML estimate / true (1 = unbiased)") +
  theme_kpower(grid = "none") +
  theme(axis.ticks = element_blank(),
        legend.position  = "right",
        legend.direction = "vertical",
        legend.key.width = unit(8, "pt"))

save_fig(p_tl, file.path(OUT_BASE, "tl_ratio_heatmap.pdf"),
         width = "single", height = 6.0)
