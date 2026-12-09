# Check the HPC environment before starting.
#
#   Rscript check_env.R

source(file.path(local({
  f <- sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE))
  if (length(f)) dirname(normalizePath(f)) else getwd()
}), "config.R"))

ok <- TRUE
want <- function(cond, msg) {
  cat(if (cond) "  ok   " else "  WARN ", msg, "\n", sep = "")
  if (!cond) ok <<- FALSE
}

cat("R ", R.version$major, ".", R.version$minor, "\n", sep = "")
for (p in c("kpower", "processx", "ggplot2", "ape"))
  want(requireNamespace(p, quietly = TRUE), paste("package", p, "installed"))
if (requireNamespace("kpower", quietly = TRUE)) {
  want(as.character(packageVersion("kpower")) == "0.1.0",
       paste("kpower version", packageVersion("kpower"),
             "(needs the commit adding fixed_tree / tree_search = \"ML\")"))
  want("kpower_survey" %in% getNamespaceExports("kpower"), "kpower_survey() available")
  want(any(grepl('"ML"', deparse(kpower:::resolve_tree_search))),
       "kpower supports tree_search = \"ML\" (full tree search)")
}

v <- tryCatch(sub("\n.*", "", processx::run(IQTREE, "--version",
                                            error_on_status = FALSE)$stdout),
              error = function(e) "")
want(grepl(paste0("version ", gsub(".", "\\.", IQTREE_VERSION, fixed = TRUE)), v),
     paste0("IQ-TREE: ", IQTREE, " -> ", v, " (required: ", IQTREE_VERSION, ")"))

for (ds in names(DATASETS))
  want(file.exists(file.path(DATA_DIR, DATASETS[[ds]])),
       paste0("data/", DATASETS[[ds]], " (", ds, ") present"))
cat("Cores visible:", parallel::detectCores(), "\n")
cat(if (ok) "\nReady.\n" else "\nFix the WARN lines (or accept them) before running.\n")
