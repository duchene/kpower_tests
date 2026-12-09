# Collect every finished rep from results/<scenario>_L<length>/rep_NN.tar.gz,
# check the set, and write results/summary.csv: one row per survey (scenario x
# length x rep), the columns written by run_unit.R.
#
#   Rscript merge.R
#
# The copy used by the analysis scripts is ../data/simulation/summary.csv.

source(file.path(local({
  f <- sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE))
  if (length(f)) dirname(normalizePath(f)) else getwd()
}), "config.R"))

tars <- Sys.glob(file.path(OUT_BASE, "*_L*", "rep_*.tar.gz"))
if (!length(tars)) stop("No finished units under ", OUT_BASE)
rows <- lapply(tars, function(f) {
  member <- paste0(sub("\\.tar\\.gz$", "", basename(f)), "/summary_row.csv")
  x <- system2("tar", c("xzf", shQuote(f), "-O", member), stdout = TRUE)
  read.csv(text = x, stringsAsFactors = FALSE)
})
all <- do.call(rbind, rows)
all <- all[order(all$seq_length, all$scenario, all$rep), ]
stopifnot(!anyDuplicated(all[, c("scenario", "rep")]))
write.csv(all, file.path(OUT_BASE, "summary.csv"), row.names = FALSE)

## Checks ----------------------------------------------------------------------
cat(sprintf("%d reps in %d archives -> results/summary.csv\n", nrow(all), length(tars)))
cnt <- table(factor(all$scenario, levels = as.vector(outer(SCENARIOS, sort(unique(all$seq_length)), paste, sep = "_L"))))
cat(sprintf("Per scenario x length: min %d, max %d reps (want %d)\n", min(cnt), max(cnt), length(REPS)))
if (any(cnt != length(REPS))) print(cnt[cnt != length(REPS)])
nb <- all[all$nboot_R != B | all$nboot_H != B | all$nboot_T != B,
          c("scenario", "rep", "nboot_R", "nboot_H", "nboot_T")]
cat(sprintf("Reps with < %d bootstrap replicates in some family: %d\n", B, nrow(nb))); if (nrow(nb)) print(nb)
cat(sprintf("Reps with an NA family BIC: %d\n", sum(is.na(all$R_BIC) | is.na(all$H_BIC) | is.na(all$T_BIC))))
cat(sprintf("Reps hitting the K ceiling: %d\n",
            sum(all$R_ceiling | all$H_ceiling | all$T_ceiling, na.rm = TRUE)))
logs <- Sys.glob(file.path(BUNDLE_DIR, "logs", "kpower_sim*.log"))
hits <- function(pat) sum(vapply(logs, function(f) any(grepl(pat, readLines(f, warn = FALSE), fixed = TRUE)), TRUE))
cat(sprintf("Logs mentioning a NULL family: %d; a FAILED unit: %d (of %d logs)\n",
            hits("family(ies) returned NULL"), hits("FAILED"), length(logs)))

all$correct <- all$correct_family & all$correct_K
cat("Correct family & K (BIC) by length:\n")
print(round(tapply(all$correct, all$seq_length, mean), 3))
