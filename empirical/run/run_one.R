# Run kpower_survey() for ONE dataset x family.
#
#   Rscript run_one.R <dataset> <family> <n_cores>
#   e.g. Rscript run_one.R rum T 20          (family: R, H or T)
#
# Writes results/<dataset>/family_<X>/:
#   survey_result.rds  (written last, so its presence marks the job done;
#                       reruns skip it), survey_comparison.csv, kpower_<X>.pdf,
#   survey_runs/       IQ-TREE working files

suppressPackageStartupMessages(library(kpower))
source(file.path(local({
  f <- sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE))
  if (length(f)) dirname(normalizePath(f)) else getwd()
}), "config.R"))

args <- commandArgs(TRUE)
if (length(args) != 3) stop("usage: Rscript run_one.R <dataset> <R|H|T> <n_cores>")
ds      <- args[1]
mt      <- paste0("+", args[2])
n_cores <- as.integer(args[3])
stopifnot(ds %in% names(DATASETS), mt %in% MIX_TYPES)

out <- fam_dir(ds, mt)
rds <- file.path(out, "survey_result.rds")
if (file.exists(rds)) { message("done already: ", rds); quit(status = 0) }
dir.create(out, recursive = TRUE, showWarnings = FALSE)

check_iqtree(IQTREE)
message(sprintf("[%s] %s %s  K = 1..%d, B = %d, %d cores",
                format(Sys.time(), "%F %T"), ds, mt, K_MAX, B, n_cores))

res <- kpower_survey(
  alignment  = file.path(DATA_DIR, DATASETS[[ds]]),
  K_max      = K_MAX,
  mix_types  = mt,
  base_model = BASE_MODEL,
  ic         = IC,
  fixed_tree = FIXED_TREE,
  tree_search = TREE_SEARCH,
  B          = B,
  seed       = SEED,
  outdir     = file.path(out, "survey_runs"),
  iqtree_bin = IQTREE,
  n_cores    = n_cores,
  threads    = THREADS,
  timeout    = TIMEOUT
)

if (!is.null(res$comparison))
  write.csv(res$comparison, file.path(out, "survey_comparison.csv"), row.names = FALSE)
for (m in names(res$plots)) {
  p <- res$plots[[m]]; if (is.null(p)) next
  tryCatch(suppressWarnings(ggplot2::ggsave(
    file.path(out, paste0("kpower_", gsub("[^A-Za-z0-9]", "", m), ".pdf")),
    plot = p, width = 7, height = 5)), error = function(e) NULL)
}
fam <- res$families[[mt]]
# A failed family (kpower logs "Survey failed" and returns NULL) must not be
# saved as survey_result.rds, or reruns would skip it and merge.R would count
# it as done. Keep the object for inspection and fail the Slurm task instead.
if (is.null(fam) || is.null(fam$power_all$BIC)) {
  saveRDS(res, file.path(out, "survey_result_FAILED.rds"))
  stop(sprintf("%s %s: family failed, survey_result.rds NOT written", ds, mt))
}
saveRDS(res, rds)

message(sprintf("[%s] done %s %s: K_best (BIC) = %s, power = %s, %.1f h",
                format(Sys.time(), "%F %T"), ds, mt,
                fam$power_all$BIC$K_best, fam$power_all$BIC$power,
                res$elapsed / 3600))
