# Step 1: did each information criterion select the simulation model?
#
# One row per simulated alignment (scenario x length x rep) and criterion
# (AIC, AICc, BIC). For each criterion, take the K that minimises it within
# each family on the simulated alignment, then the family with the lowest such
# value. All three families are scored on the same alignment, so their ICs are
# directly comparable.
#   correct_family  the selected family is the one that simulated the data
#   correct_K       the selected K is the simulated K
#   success         both
#
# This is NOT the power_AIC / power_AICc / power_BIC columns of summary.csv.
# Those pool bootstrap IC tables across families, but each family simulates its
# own bootstrap alignments, so they compare scores on different data.
#
# Input : <SIM_RESULTS>/<scenario>/rep_NN/survey_result.rds
#         data/simulation/summary.csv (scenario labels; BIC call cross-checked)
# Output: data/simulation/correct_by_ic.csv

source(file.path(local({
  f <- sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE))
  if (length(f)) dirname(normalizePath(f)) else getwd()
}), "00_paths.R"))
need_sim_results()

raw <- read.csv(file.path(SIM_DATA, "summary.csv"), stringsAsFactors = FALSE)
raw$correct_family <- as.logical(raw$correct_family)
raw$correct_K      <- as.logical(raw$correct_K)
raw$success        <- raw$correct_family & raw$correct_K

IC_LEVELS <- c("AIC", "AICc", "BIC")

correct_from_survey <- function(rds_path, true_type, true_K) {
  s <- tryCatch(readRDS(rds_path), error = function(e) NULL)
  if (is.null(s) || is.null(s$families)) return(NULL)
  do.call(rbind, lapply(IC_LEVELS, function(ic) {
    # best (K, IC value) per family on the simulated alignment
    per_fam <- lapply(s$families, function(f) {
      emp <- f$empirical
      if (is.null(emp) || !ic %in% names(emp) || !nrow(emp)) return(NULL)
      i <- which.min(emp[[ic]])
      data.frame(fam = f$mix_type, bestK = emp$K[i], val = emp[[ic]][i])
    })
    per_fam <- do.call(rbind, per_fam[!vapply(per_fam, is.null, logical(1))])
    if (is.null(per_fam) || !nrow(per_fam)) return(NULL)
    win <- per_fam[which.min(per_fam$val), ]
    data.frame(ic = ic,
               correct_family = win$fam == true_type,
               correct_K      = win$bestK == true_K)
  }))
}

message("Scanning survey_result.rds files for AIC/AICc/BIC recovery ...")
meta <- unique(raw[, c("scenario", "rep", "true_type", "true_K", "tag", "seq_length")])
rows <- vector("list", nrow(meta))
for (i in seq_len(nrow(meta))) {
  m   <- meta[i, ]
  rds <- file.path(SIM_RESULTS, m$scenario, sprintf("rep_%02d", m$rep), "survey_result.rds")
  if (!file.exists(rds)) next
  r <- correct_from_survey(rds, m$true_type, m$true_K)
  if (is.null(r)) next
  rows[[i]] <- data.frame(
    scenario = m$scenario, rep = m$rep, true_type = m$true_type,
    true_K = m$true_K, tag = m$tag, seq_length = m$seq_length, r,
    row.names = NULL)
}
missing <- vapply(rows, is.null, logical(1))
if (any(missing))
  warning(sum(missing), " of ", nrow(meta), " reps in summary.csv have no usable survey_result.rds")
cbi <- do.call(rbind, rows[!missing])
cbi$success <- cbi$correct_family & cbi$correct_K
write.csv(cbi, file.path(SIM_DATA, "correct_by_ic.csv"), row.names = FALSE)
message("Wrote data/simulation/correct_by_ic.csv (", nrow(cbi), " rows, ",
        nrow(cbi) / length(IC_LEVELS), " reps)")

# Cross-check: the BIC call recomputed here should match the one kpower_survey()
# made at run time (summary.csv).
chk <- merge(cbi[cbi$ic == "BIC", c("scenario", "rep", "success")],
             data.frame(scenario = raw$scenario, rep = raw$rep, success_csv = raw$success),
             by = c("scenario", "rep"))
message(sprintf("BIC calls differing from summary.csv: %d of %d",
                sum(chk$success != chk$success_csv, na.rm = TRUE), nrow(chk)))
