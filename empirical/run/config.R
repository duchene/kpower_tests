# Shared settings for the empirical kpower surveys. Every data set and family
# gets identical conditions, so their results can be compared directly.

BUNDLE_DIR <- local({
  f <- sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE))
  if (length(f)) dirname(normalizePath(f)) else getwd()
})
DATA_DIR <- file.path(BUNDLE_DIR, "data")
OUT_BASE <- file.path(BUNDLE_DIR, "results")

# Alignment per data set (data/; how each was prepared: ../prep/ and
# ../README.md):
#   rum      ruminant mitogenomes                        51 x 10737
#   hbv      hepatitis B virus                           98 x 3215
#   ebola    Orthoebolavirus                             27 x 14653
#   marburg  Orthomarburgvirus + Měnglà/Dehong           16 x 16227
DATASETS <- c(
  rum     = "rum.phy",
  hbv     = "hbv.fasta",
  ebola   = "ebola.fasta",
  marburg = "marburg.fasta"
)
MIX_TYPES <- c("+R", "+H", "+T")

K_MAX      <- 8        # K = 1..8 for every family (MAST may stop lower if
                       # fewer usable candidate trees survive the filter)
B          <- 100      # bootstrap replicates per family
SEED       <- 123
BASE_MODEL <- "GTR"
IC         <- "BIC"    # primary; AIC and AICc are reported too
FIXED_TREE  <- "ML"    # full IQ-TREE ML tree search per fit (no --fast;
                       # the simulation study used NULL = --fast)
TREE_SEARCH <- "ML"    # full search for MAST window (candidate) trees and
                       # the MAST K = 1 tree
THREADS    <- 1        # IQ-TREE -T per run; parallelism comes from n_cores
TIMEOUT    <- 48 * 3600  # per IQ-TREE run; MAST at K = 8 on ~15 kb can be slow

# IQ-TREE binary: $IQTREE_BIN if set, else iqtree3 on PATH. Must be 3.1.4 to
# match the simulation study (check_env.R checks this).
IQTREE_VERSION <- "3.1.4"
IQTREE <- Sys.getenv("IQTREE_BIN", unname(Sys.which("iqtree3")))
if (!nzchar(IQTREE)) stop("iqtree3 not found: put it on PATH or set IQTREE_BIN.")

fam_dir <- function(ds, mt)
  file.path(OUT_BASE, ds, paste0("family_", gsub("[^A-Za-z0-9]", "", mt)))
