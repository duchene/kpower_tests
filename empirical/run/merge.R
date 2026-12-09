# Stitch each dataset's per-family results into one kpower_survey object and
# write a comparison table across all datasets.
#
#   Rscript merge.R
#
# Writes, for every dataset with at least one finished family:
#   results/<dataset>_survey.rds    families / comparison / best / plots,
#                                   the layout analysis/07_empirical_ic_rank.R
#                                   reads (via ../collect_results.sh)
#   results/comparison_all.csv      one row per dataset x family (K_best,
#                                   IC values, power under AIC/AICc/BIC)
# Missing families are reported and left out, so it can be run mid-way.

source(file.path(local({
  f <- sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE))
  if (length(f)) dirname(normalizePath(f)) else getwd()
}), "config.R"))

all_cmp <- list()
for (ds in names(DATASETS)) {
  per <- list()
  for (mt in MIX_TYPES) {
    f <- file.path(fam_dir(ds, mt), "survey_result.rds")
    if (file.exists(f)) per[[mt]] <- readRDS(f)
  }
  missing <- setdiff(MIX_TYPES, names(per))
  message(sprintf("%-8s finished: %-10s missing: %s", ds,
                  paste(names(per), collapse = " "),
                  if (length(missing)) paste(missing, collapse = " ") else "-"))
  if (!length(per)) next

  # Build merged lists by hand: c() on named lists of named lists gives
  # compound names ("+R.+R") that miss on lookup by mix_type.
  surv <- per[[1]]
  surv$families <- setNames(lapply(per, function(x) x$families[[1]]), names(per))
  surv$plots <- Filter(Negate(is.null),
                       setNames(lapply(per, function(x) x$plots[[1]]), names(per)))
  surv$comparison <- do.call(rbind, lapply(per, `[[`, "comparison"))
  rownames(surv$comparison) <- NULL
  ok <- surv$comparison[!is.na(surv$comparison[[IC]]), , drop = FALSE]
  surv$best <- if (!nrow(ok)) list(mix_type = NA, K = NA, ic_value = NA) else {
    i <- which.min(ok[[IC]])
    list(mix_type = ok$mix_type[i], K = ok$K_best[i], ic_value = ok[[IC]][i])
  }
  surv$timings <- vapply(per, `[[`, numeric(1), "elapsed")
  surv$settings <- list(K_max = K_MAX, B = B, seed = SEED, base_model = BASE_MODEL,
                        fixed_tree = FIXED_TREE, tree_search = TREE_SEARCH,
                        iqtree_required = IQTREE_VERSION)
  saveRDS(surv, file.path(OUT_BASE, paste0(ds, "_survey.rds")))

  cmp <- surv$comparison
  all_cmp[[ds]] <- data.frame(dataset = ds, cmp,
                              elapsed_h = round(surv$timings[cmp$mix_type] / 3600, 2))
}

if (length(all_cmp)) {
  out <- do.call(rbind, all_cmp)
  write.csv(out, file.path(OUT_BASE, "comparison_all.csv"), row.names = FALSE)
  print(out[, intersect(c("dataset", "mix_type", "K_best", "BIC", "power_BIC",
                          "ceiling_limited", "elapsed_h"), names(out))],
        row.names = FALSE)
}
