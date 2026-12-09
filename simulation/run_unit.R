# Simulate ONE replicate alignment and run kpower_survey() on it.
#
#   Rscript run_unit.R <scenario> <length> <rep> <n_cores> <workdir>
#   e.g. Rscript run_unit.R T_K3_sep 3000 11 10 $TMPDIR/u
#
# Writes to <workdir>/rep/: sim.phy, sim_params.txt, class_k_tree.nwk (+H/+T),
# survey_result.rds, summary_row.csv (written last = success). IQ-TREE working
# files go to <workdir>/survey_runs. task.sh packs both into one
# results/<scenario>_L<length>/rep_NN.tar.gz. The plots kpower draws are kept
# inside survey_result.rds as surv$plots.

suppressPackageStartupMessages(library(kpower))
source(file.path(local({
  f <- sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE))
  if (length(f)) dirname(normalizePath(f)) else getwd()
}), "config.R"))
source(file.path(BUNDLE_DIR, "lib_sim.R"))

args <- commandArgs(TRUE)
if (length(args) != 5) stop("usage: Rscript run_unit.R <scenario> <length> <rep> <n_cores> <workdir>")
scen    <- args[1]
L       <- as.integer(args[2])
r       <- as.integer(args[3])
N_CORES <- as.integer(args[4])
workdir <- args[5]
stopifnot(scen %in% SCENARIOS, L %in% LENGTHS_ALL, r %in% REPS)
label   <- sprintf("%s_L%d", scen, L)
res_dir <- file.path(workdir, "rep")

# Fraction of bootstrap replicates whose minimum IC across all (family, K)
# matches the truth. Written to the power_AIC / power_AICc / power_BIC columns
# of the summary, which the paper does NOT use: each family simulates its own
# replicate alignments, so this pools ICs across different data sets. The
# power reported in the paper is the within-family power_all in
# survey_result.rds (see analysis/03_reported_power.R).
ground_truth_power <- function(families, true_type, true_K) {
  parts <- Filter(Negate(is.null), lapply(names(families), function(mt) {
    fam <- families[[mt]]
    if (is.null(fam) || is.null(fam$sim_ic)) return(NULL)
    df <- fam$sim_ic; df$mix_type <- mt
    df[, c("replicate", "mix_type", "K", "AIC", "AICc", "BIC")]
  }))
  if (!length(parts)) return(c(AIC = NA_real_, AICc = NA_real_, BIC = NA_real_))
  long <- do.call(rbind, parts)
  vapply(c("AIC", "AICc", "BIC"), function(crit) {
    mean(vapply(unique(long$replicate), function(rr) {
      sub <- long[long$replicate == rr & is.finite(long[[crit]]), ]
      if (!nrow(sub)) return(NA)
      i <- which.min(sub[[crit]])
      isTRUE(sub$mix_type[i] == true_type) && isTRUE(sub$K[i] == true_K)
    }, logical(1)), na.rm = TRUE)
  }, numeric(1))
}

check_iqtree(IQTREE)
params    <- simulate_rep(scen, L, r, res_dir)
true_K    <- as.integer(params$K)
true_type <- params$type
tag       <- params$tag

message(sprintf("[%s] %s rep=%02d  (true %s K=%d, %s, L=%d, seed %d), %d cores",
                format(Sys.time(), "%F %T"), label, r, true_type, true_K,
                tag, L, params$seed, N_CORES))

surv <- kpower_survey(
  alignment  = file.path(res_dir, "sim.phy"),
  K_max      = K_MAX,
  mix_types  = MIX_TYPES,
  ic         = "BIC",
  fixed_tree = FIXED_TREE,
  fast_trees = FAST_TREES,
  B          = B,
  outdir     = file.path(workdir, "survey_runs"),
  iqtree_bin = IQTREE,
  n_cores    = N_CORES,
  threads    = THREADS
)

null_fams <- names(surv$families)[vapply(surv$families, is.null, logical(1))]
if (length(null_fams))
  warning("family(ies) returned NULL: ", paste(null_fams, collapse = ", "))

saveRDS(surv, file.path(res_dir, "survey_result.rds"))

comp <- surv$comparison
best <- surv$best
gtp  <- ground_truth_power(surv$families, true_type, true_K)

row <- data.frame(
  scenario = label, rep = r, true_type = true_type, true_K = true_K,
  tag = tag, seq_length = L, B = B,
  best_mix_type = best$mix_type, best_K = best$K,
  best_BIC = round(best$ic_value, 1),
  correct_family = (best$mix_type == true_type),
  correct_K = (best$K == true_K),
  power_AIC = round(unname(gtp["AIC"]), 4),
  power_AICc = round(unname(gtp["AICc"]), 4),
  power_BIC = round(unname(gtp["BIC"]), 4),
  elapsed_sec = if (!is.null(surv$elapsed)) round(surv$elapsed, 1) else NA_real_,
  stringsAsFactors = FALSE
)
for (mt in MIX_TYPES) {
  m  <- gsub("[+*]", "", mt)
  cr <- comp[comp$mix_type == mt, ]
  one <- nrow(cr) == 1
  row[[paste0(m, "_K")]]       <- if (one) cr$K_best else NA
  row[[paste0(m, "_BIC")]]     <- if (one) round(cr$BIC, 1) else NA
  row[[paste0(m, "_Kmaxeff")]] <- if (one && !is.null(cr$K_max_effective)) cr$K_max_effective else NA_integer_
  row[[paste0(m, "_ceiling")]] <- if (one && !is.null(cr$ceiling_limited)) cr$ceiling_limited else NA
}
tfam <- surv$families[["+T"]]
if (!is.null(tfam) && !is.null(tfam$sim_ic) && !is.null(tfam$sim_ic$K_max_effective)) {
  reps <- unique(tfam$sim_ic[, c("replicate", "K_max_effective", "n_dropped", "below_K_best")])
  row$T_rep_dropped  <- round(mean(as.numeric(reps$n_dropped)), 3)
  row$T_rep_below_Kb <- round(mean(as.logical(reps$below_K_best)), 3)
} else {
  row$T_rep_dropped <- NA_real_; row$T_rep_below_Kb <- NA_real_
}
# Bootstrap replicates that survived per family (want B each).
for (mt in MIX_TYPES) {
  x <- surv$families[[mt]]
  row[[paste0("nboot_", gsub("[+*]", "", mt))]] <-
    if (is.null(x) || is.null(x$sim_ic)) 0L else length(unique(x$sim_ic$replicate))
}

write.csv(row, file.path(res_dir, "summary_row.csv"), row.names = FALSE)
message(sprintf("[%s] done %s rep=%02d: best %s K=%d, elapsed %.0f s",
                format(Sys.time(), "%F %T"), label, r, best$mix_type, best$K,
                row$elapsed_sec))
