# Shared settings for the simulation study: 12 scenarios (+R/+H/+T x K = 2/3 x
# sep/close) x 6 alignment lengths x 100 replicate alignments = 7,200 surveys.
# Sourced by run_unit.R, jobs.R and merge.R.

BUNDLE_DIR <- local({
  f <- sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE))
  if (length(f)) dirname(normalizePath(f)) else getwd()
})
OUT_BASE  <- file.path(BUNDLE_DIR, "results")     # results/<scenario>_L<length>/rep_NN.tar.gz
SCEN_CSV  <- file.path(BUNDLE_DIR, "scenarios.csv")   # rep-1 parameters of every scenario x length
TEST_TREE <- file.path(BUNDLE_DIR, "test_tree.nwk")   # the shared 20-taxon tree

LENGTHS_ALL <- c(100L, 300L, 1000L, 3000L, 6000L, 9000L)
REPS        <- 1:100

SCENARIOS <- with(expand.grid(tag = c("sep", "close"), K = 2:3, fam = c("R", "H", "T"),
                              stringsAsFactors = FALSE),
                  sprintf("%s_K%d_%s", fam, K, tag))

# kpower_survey() settings, the same for every survey.
K_MAX      <- 5        # evaluate K = 1..K_MAX
B          <- 100      # bootstrap replicates per family
THREADS    <- 1        # IQ-TREE threads per run
FIXED_TREE <- NULL     # NULL = IQ-TREE's --fast tree search for each fit
FAST_TREES <- TRUE     # GTR+R --fast for MAST candidate trees
MIX_TYPES  <- c("+R", "+H", "+T")

# IQ-TREE binary: $IQTREE_BIN if set, else iqtree3 on PATH. The study used 3.1.4.
IQTREE_VERSION <- "3.1.4"
IQTREE <- Sys.getenv("IQTREE_BIN", unname(Sys.which("iqtree3")))
if (!nzchar(IQTREE)) stop("iqtree3 not found: put it on PATH or set IQTREE_BIN.")
