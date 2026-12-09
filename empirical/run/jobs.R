# Print the job list ("<dataset> <family>"), slowest first: +T (MAST) before
# +H and +R, and within a family the largest alignment first. Jobs already
# finished (survey_result.rds present) are left out. Set KPOWER_DATASETS to
# run a subset, e.g. KPOWER_DATASETS=hbv,ebola,marburg.
#
#   Rscript jobs.R > jobs.txt

source(file.path(local({
  f <- sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE))
  if (length(f)) dirname(normalizePath(f)) else getwd()
}), "config.R"))

only <- strsplit(Sys.getenv("KPOWER_DATASETS"), ",")[[1]]
if (length(only)) {
  bad <- setdiff(only, names(DATASETS))
  if (length(bad)) stop("unknown dataset(s): ", paste(bad, collapse = ", "))
  DATASETS <- DATASETS[only]
}
size <- file.size(file.path(DATA_DIR, DATASETS))
j <- expand.grid(ds = names(DATASETS), fam = c("T", "H", "R"),
                 stringsAsFactors = FALSE)
j$size <- size[match(j$ds, names(DATASETS))]
j <- j[order(match(j$fam, c("T", "H", "R")), -j$size), ]
done <- file.exists(file.path(vapply(seq_len(nrow(j)), function(i)
  fam_dir(j$ds[i], paste0("+", j$fam[i])), ""), "survey_result.rds"))
writeLines(sprintf("%s %s", j$ds[!done], j$fam[!done]))
