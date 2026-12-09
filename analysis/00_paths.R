# Paths shared by the analysis scripts. Every script sources this first.
#
# Run the scripts with Rscript from any directory (Rscript analysis/04_abc_heatmaps.R)
# or source() them with the working directory set to analysis/.

ANALYSIS_DIR <- local({
  f <- sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE))
  if (length(f)) dirname(normalizePath(f)) else getwd()
})
ROOT <- dirname(ANALYSIS_DIR)

# Raw output of the simulation surveys, one folder per replicate:
#   <SIM_RESULTS>/<scenario>_L<length>/rep_NN/survey_result.rds, survey_runs/, ...
# Too large for git (see README.md, "Raw results"). Only the extraction steps
# 01-03 read it; set KPOWER_SIM_RESULTS if it is unpacked somewhere else.
SIM_RESULTS <- Sys.getenv("KPOWER_SIM_RESULTS", file.path(ROOT, "simulation", "results"))

SIM_DATA  <- file.path(ROOT, "data", "simulation")   # per-replicate tables (01-03 write, 04-06 and 10 read)
EMP_DATA  <- file.path(ROOT, "data", "empirical")    # empirical survey results and gene-map inputs
EMP_ALN   <- file.path(ROOT, "empirical", "run", "data")   # the four final alignments
TEST_TREE <- file.path(ROOT, "simulation", "test_tree.nwk")
FIG_DIR   <- file.path(ROOT, "figures")
TAB_DIR   <- file.path(ROOT, "tables")
CACHE_DIR <- file.path(ANALYSIS_DIR, "cache")        # plot objects passed from 08 to 09; not tracked

# Grobs are measured before a figure device is open; without this R would
# open its default device and leave an Rplots.pdf behind.
if (!interactive()) grDevices::pdf(NULL)

need_sim_results <- function() {
  if (!length(Sys.glob(file.path(SIM_RESULTS, "[RHT]_K*", "rep_*", "survey_result.rds"))))
    stop("No simulation results under ", SIM_RESULTS,
         ".\nDownload and unpack the raw results (README.md) or set KPOWER_SIM_RESULTS.",
         call. = FALSE)
}
