# Clean the ruminant mitogenome alignment (Chen et al. 2019, Science
# 364:eaav6202; rum.mitogenome.aln.phy, 52 taxa x 10,737 sites).
#
# The outgroup (Orcinus orca) was removed and misspelt taxon names corrected by
# hand beforehand, giving rum.mitogenome.aln.clean.phy (51 taxa). This script
# only filters sites, and at these thresholds it removes none: its output is
# the analysed alignment, empirical/run/data/rum.phy (51 x 10,737).
#
# Input : empirical/prep/raw/rum.mitogenome.aln.clean.phy
# Output: empirical/prep/work/rum/rum.phy (not tracked)
#
#   Rscript empirical/prep/rum_clean_alignment.R
#
# Filters applied (in order):
#   1. Drop columns where the gap/ambiguous fraction exceeds `gap_thresh`
#   2. Drop columns whose most-frequent base is below `min_conserved`
#      (i.e. hyper-variable / likely-saturated sites). Set to 0 to skip.
#   3. Sanity check: alignment still has >= `min_sites` columns
#
# Inputs and outputs are PHYLIP sequential format.

library(ape)

# -------- paths & thresholds (edit here) -------------------------------------
PREP <- local({
  f <- sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE))
  if (length(f)) dirname(normalizePath(f)) else getwd()
})
in_phy        <- file.path(PREP, "raw", "rum.mitogenome.aln.clean.phy")
out_phy       <- file.path(PREP, "work", "rum", "rum.phy")
dir.create(dirname(out_phy), recursive = TRUE, showWarnings = FALSE)
gap_thresh    <- 0.2    # max fraction of gap/N/? per column
min_conserved <- 0      # min fraction of most-common base per column (0 = off)
min_sites     <- 100
# -----------------------------------------------------------------------------

aln <- read.dna(in_phy, format = "sequential")
m   <- as.character(aln)                    # taxa x sites character matrix
n   <- nrow(m)

bad_chars <- c("-", "n", "N", "?", "x", "X")

# Filter 1: gappy columns
gap_frac  <- colSums(matrix(m %in% bad_chars, nrow = n)) / n
keep_gap  <- gap_frac <= gap_thresh
cat(sprintf("Gappy filter: kept %d / %d columns (gap_thresh = %.2f)\n",
            sum(keep_gap), ncol(m), gap_thresh))
m <- m[, keep_gap, drop = FALSE]

# Filter 2: hyper-variable columns
if (min_conserved > 0) {
  cons_frac <- apply(m, 2, function(col) {
    col <- col[!(col %in% bad_chars)]
    if (length(col) == 0) return(0)
    max(table(col)) / length(col)
  })
  keep_cons <- cons_frac >= min_conserved
  cat(sprintf("Conservation filter: kept %d / %d columns (min_conserved = %.2f)\n",
              sum(keep_cons), ncol(m), min_conserved))
  m <- m[, keep_cons, drop = FALSE]
}

stopifnot(ncol(m) >= min_sites)
cat(sprintf("Final alignment: %d taxa x %d sites\n", nrow(m), ncol(m)))

aln_out <- as.DNAbin(m)
write.dna(aln_out, out_phy, format = "sequential", nbcol = -1, colsep = "")
cat("Wrote:", out_phy, "\n")
