# Filter the HBV alignment for kpower.
#
# Input : empirical/prep/raw/hbv_clean_dedup_relin_aligned_with_recombinants.fasta
#         (3,335 seqs x 4,404 cols, already aligned & anchored to NC_003977 —
#          do NOT re-linearise; accessions in tables/hbv_raw_accessions.csv)
#         empirical/prep/raw/recombinant_new_sequences_metadata.csv (optional)
# Output: empirical/prep/work/hbv/ (not tracked)
#         hbv_filtered.fasta       101 x 3,215 after filters 1-4
#         hbv.fasta                98 x 3,215 after filter 5: the analysed
#                                  alignment, empirical/run/data/hbv.fasta
#         site_occupancy.csv       per-site occupancy (pass 1, all taxa)
#         dereplication.csv        cluster membership + representatives
#
# Filters, in order:
#   1. Site occupancy: keep columns where the fraction of real bases
#      (non gap/N/?/X) across taxa is >= min_occupancy (default 0.50).
#   2. Taxon coverage (optional, off by default): drop sequences whose
#      fraction of real bases over the KEPT columns is < min_taxon_cov.
#   3. Taxon dereplication by sequence similarity (select_method):
#        "greedy"  — CD-HIT / UCLUST / VSEARCH-style incremental clustering,
#                    and the default. Sequences are ordered by completeness
#                    (the analogue of CD-HIT's length ordering, since all
#                    rows here are the same aligned width); the first
#                    unassigned sequence becomes a seed, everything within
#                    (1 - identity_threshold) of it is absorbed, repeat.
#                    Guarantees every RETAINED pair is more than the
#                    threshold apart — the actual non-redundancy property —
#                    and matches the CD-HIT step recommended in the dataset
#                    README (caveat 2: genotype B's 1,986 near-identical
#                    genomes would otherwise swamp the tree).
#        "linkage" — complete-linkage hierarchical clustering, one
#                    representative per cluster, cut either at
#                    identity_threshold or to exactly n_taxa clusters. Bounds
#                    the WITHIN-cluster distance only: representatives of
#                    different clusters can be arbitrarily close, so the
#                    retained set is NOT guaranteed non-redundant. Kept for
#                    comparison and because the tree can be re-cut at any
#                    height for free.
#        "random"  — uniform random subsample (keeps B's redundancy in
#                    proportion, so not recommended here).
#      keep_accessions force-retains named sequences regardless of
#      similarity. Empty by default: this is a power analysis over the
#      alignment, so no individual tip needs to be present, and forcing in
#      closely-related genomes would break the separation guarantee above.
#   4. Site occupancy again, recomputed over the RETAINED taxa only. Columns
#      that passed filter 1 across 3,335 sequences are not necessarily
#      occupied across a 200-sequence subset, and all-gap columns are dead
#      parameters in a mixture-model fit.
#
#   5. Taxon coverage over the final columns: drop genomes with fewer than
#      final_taxon_cov (50%) real bases. This removes X75660.1, X75661.1 and
#      X75662.1 (about 20% coverage each; the next lowest is 56%). The filter
#      was first applied by hand after this script; it is written out here so
#      the whole route to the analysed alignment is in one place. The columns
#      are not filtered again, so the alignment keeps the 3,215 columns of
#      hbv_filtered.fasta.
#
#   Rscript empirical/prep/hbv_filter_alignment.R

suppressPackageStartupMessages(library(ape))

# -------- paths & thresholds (edit here) --------------------------------------
PREP <- local({
  f <- sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE))
  if (length(f)) dirname(normalizePath(f)) else getwd()
})
raw  <- file.path(PREP, "raw")
work <- file.path(PREP, "work", "hbv")
in_fasta      <- file.path(raw, "hbv_clean_dedup_relin_aligned_with_recombinants.fasta")
geno_csv      <- file.path(raw, "recombinant_new_sequences_metadata.csv")  # NA = skip
out_fasta     <- file.path(work, "hbv_filtered.fasta")
out_final     <- file.path(work, "hbv.fasta")
out_occupancy <- file.path(work, "site_occupancy.csv")
out_derep     <- file.path(work, "dereplication.csv")

min_occupancy <- 0.50   # min fraction of real bases per column (site filter)
min_taxon_cov <- 0      # min fraction of real bases per taxon; 0 = off
n_taxa        <- NULL   # exact target tip count (linkage only); NULL = threshold
identity_threshold <- 0.96  # drop sequences >= this identical (CD-HIT -c 0.96)
select_method <- "greedy"   # "greedy" (CD-HIT-style), "linkage", or "random"
dist_model    <- "raw"  # dist.dna model: "raw" = p-distance, or "TN93" etc.
dist_cache    <- file.path(work, "derep_dist.rds")  # distance-matrix cache (slow step)
final_taxon_cov <- 0.50  # filter 5: min fraction of real bases per retained taxon
min_sites     <- 100    # sanity floor on the filtered alignment
seed          <- 123

# Accessions to force-retain regardless of similarity. Empty = none.
# (The 18 French Polynesia focal genomes are sprintf("OR2500%d", 45:62) if a
# downstream analysis ever needs them pinned in.)
keep_accessions <- character(0)
# -----------------------------------------------------------------------------

set.seed(seed)
dir.create(work, showWarnings = FALSE, recursive = TRUE)

bad_chars <- c("-", "n", "N", "?", "x", "X", ".", "~")

# Fraction of real (non gap/ambiguous) bases per row of a character matrix
row_completeness <- function(m) {
  1 - rowSums(matrix(m %in% bad_chars, nrow = nrow(m))) / ncol(m)
}

cat("Reading", in_fasta, "...\n")
aln <- read.dna(in_fasta, format = "fasta", as.character = TRUE)
if (is.null(dim(aln))) stop("Input is not an aligned matrix (ragged sequences).")
cat(sprintf("Input: %d taxa x %d sites\n", nrow(aln), ncol(aln)))

# The 2,825 added genomes carry a GenBank description after the accession
# (">LC884508.1 Hepatitis B virus ..."), while the 510 backbone genomes are
# bare accessions. Spaces and commas are illegal in unquoted Newick and break
# the PHYLIP intermediates kpower writes for MAST, so keep the accession only.
n_desc <- sum(grepl("[[:space:]]", rownames(aln)))
if (n_desc > 0) {
  rownames(aln) <- sub("[[:space:]].*$", "", rownames(aln))
  cat(sprintf("Trimmed GenBank descriptions from %d taxon names\n", n_desc))
  if (anyDuplicated(rownames(aln)))
    stop("Trimming descriptions created duplicate taxon names.")
}

# --- Filter 1: site occupancy -------------------------------------------------
is_bad    <- matrix(aln %in% bad_chars, nrow = nrow(aln))
occupancy <- 1 - colSums(is_bad) / nrow(aln)

write.csv(
  data.frame(site = seq_along(occupancy),
             occupancy = round(occupancy, 4),
             kept = occupancy >= min_occupancy),
  out_occupancy, row.names = FALSE)

keep_site <- occupancy >= min_occupancy
cat(sprintf("Site filter (occupancy >= %.2f): kept %d / %d columns\n",
            min_occupancy, sum(keep_site), ncol(aln)))
aln <- aln[, keep_site, drop = FALSE]

# --- Filter 2: taxon coverage over the kept columns ---------------------------
if (min_taxon_cov > 0) {
  keep_taxon <- row_completeness(aln) >= min_taxon_cov
  cat(sprintf("Taxon filter (coverage >= %.2f): kept %d / %d sequences\n",
              min_taxon_cov, sum(keep_taxon), nrow(aln)))
  aln <- aln[keep_taxon, , drop = FALSE]
}

# --- Filter 3: taxon dereplication -------------------------------------------
n_dropped_taxa <- 0

if (!is.null(n_taxa) || !is.null(identity_threshold)) {

  select_method <- match.arg(select_method, c("greedy", "linkage", "random"))
  labels_full   <- rownames(aln)
  accession     <- sub("\\..*$", "", labels_full)   # strip version suffix
  forced        <- which(accession %in% keep_accessions)

  if (length(forced) > 0)
    cat(sprintf("Force-keeping %d focal genomes: %s\n",
                length(forced), paste(accession[forced], collapse = ", ")))
  if (!is.null(n_taxa) && length(forced) >= n_taxa)
    stop("keep_accessions (", length(forced), ") >= n_taxa (", n_taxa, ").")

  if (select_method == "random") {

    if (is.null(n_taxa)) stop("select_method = 'random' requires n_taxa.")
    pool <- setdiff(seq_len(nrow(aln)), forced)
    idx  <- sort(c(forced, sample(pool, n_taxa - length(forced))))
    cat(sprintf("Random subsample: %d / %d sequences (seed = %d)\n",
                n_taxa, nrow(aln), seed))

  } else {

    pool <- setdiff(seq_len(nrow(aln)), forced)
    cat(sprintf("Similarity dereplication (%s): %d sequences, %s distance\n",
                select_method, length(pool), dist_model))

    # Distances are the slow step and do not depend on the threshold or the
    # method, so cache them. Delete dist_cache (or change the site filter,
    # which changes the columns) to rebuild.
    if (file.exists(dist_cache)) {
      cached <- readRDS(dist_cache)
      if (!identical(cached$labels, rownames(aln)[pool]))
        stop("Cache ", dist_cache, " was built on a different taxon set. Delete it.")
      d <- cached$d
      cat("  loaded cached distances from", dist_cache, "\n")
    } else {
      t_dist <- Sys.time()
      d <- dist.dna(as.DNAbin(aln[pool, , drop = FALSE]),
                    model = dist_model, pairwise.deletion = TRUE)
      # Pairs sharing no comparable sites give NaN. Treat them as maximally
      # distant so they are never collapsed together.
      n_bad_pairs <- sum(!is.finite(d))
      if (n_bad_pairs > 0) {
        cat(sprintf("  %d pair(s) with no comparable sites -> set to max distance\n",
                    n_bad_pairs))
        d[!is.finite(d)] <- max(d[is.finite(d)])
      }
      cat(sprintf("  distances: %.1f s\n",
                  as.numeric(difftime(Sys.time(), t_dist, units = "secs"))))
      saveRDS(list(d = d, labels = rownames(aln)[pool]), dist_cache)
      cat("  cached distances ->", dist_cache, "\n")
    }

    dm       <- as.matrix(d)
    complete <- row_completeness(aln[pool, , drop = FALSE])

    # Greedy incremental clustering (CD-HIT / UCLUST / VSEARCH). Seeds are
    # taken in order of decreasing completeness; each seed absorbs every
    # unassigned sequence within `cut` of it. Returns the cluster assignment,
    # with seeds as the representatives.
    greedy_cluster <- function(dm, order_by, cut) {
      n      <- nrow(dm)
      order_ <- order(order_by, decreasing = TRUE)
      grp    <- integer(n)
      seeds  <- integer(0)
      for (i in order_) {
        if (grp[i] != 0L) next
        seeds <- c(seeds, i)
        k     <- length(seeds)
        # Absorb unassigned sequences within the threshold of this seed.
        grp[grp == 0L & dm[i, ] <= cut] <- k
        grp[i] <- k
      }
      list(grp = grp, reps = seeds)
    }

    # Identity ladder: always report what each threshold would leave, using
    # whichever method is selected, so the numbers match what you would get.
    ladder <- c(0.99, 0.98, 0.97, 0.96, 0.95, 0.90)
    cat("\n  identity threshold -> tips retained\n")
    for (thr in ladder) {
      n_kept <- if (select_method == "greedy")
        length(greedy_cluster(dm, complete, 1 - thr)$reps)
      else max(cutree(hclust(d, method = "complete"), h = 1 - thr))
      cat(sprintf("    %6.1f%%  %5d retained + %d forced = %5d tips\n",
                  100 * thr, n_kept, length(forced), n_kept + length(forced)))
    }
    cat("\n")

    if (select_method == "greedy") {
      cat(sprintf("  greedy dereplication at %.1f%% identity (cut %.4f)\n",
                  100 * identity_threshold, 1 - identity_threshold))
      gc_out <- greedy_cluster(dm, complete, 1 - identity_threshold)
      grp    <- gc_out$grp
      reps   <- gc_out$reps
    } else {
      hc <- hclust(d, method = "complete")
      if (!is.null(n_taxa)) {
        n_clusters <- n_taxa - length(forced)
        cat(sprintf("  complete-linkage cut to exactly %d clusters (n_taxa = %d)\n",
                    n_clusters, n_taxa))
        grp <- cutree(hc, k = n_clusters)
      } else {
        cat(sprintf("  complete-linkage cut at %.1f%% identity (height %.4f)\n",
                    100 * identity_threshold, 1 - identity_threshold))
        grp <- cutree(hc, h = 1 - identity_threshold)
      }
      # Representative per cluster: most complete sequence, ties broken by
      # medoid (smallest total distance to the rest of its cluster).
      reps <- vapply(split(seq_along(pool), grp), function(members) {
        best <- members[complete[members] == max(complete[members])]
        if (length(best) == 1) return(best)
        best[which.min(colSums(dm[best, best, drop = FALSE]))]
      }, integer(1))
    }

    # Report what was collapsed and how distinct the retained panel is.
    # For greedy, between_min is guaranteed > the cut; for linkage it is not.
    within_max <- max(vapply(split(seq_along(pool), grp), function(members) {
      if (length(members) < 2) return(0)
      max(dm[members, members])
    }, numeric(1)))
    between_min <- min(dm[reps, reps][upper.tri(diag(length(reps)))])
    sizes <- as.integer(table(grp))
    cat(sprintf("  cluster sizes: median %d, max %d (%d singletons)\n",
                median(sizes), max(sizes), sum(sizes == 1)))
    cat(sprintf("  max within-cluster distance    : %.4f\n", within_max))
    cat(sprintf("  min between-representative dist: %.4f (closest retained pair %.2f%% identical)\n",
                between_min, 100 * (1 - between_min)))

    derep <- data.frame(
      accession    = accession[pool],
      label        = labels_full[pool],
      cluster      = as.integer(grp),
      cluster_size = sizes[as.integer(grp)],
      completeness = round(complete, 4),
      representative = seq_along(pool) %in% reps)
    if (!is.na(geno_csv) && file.exists(geno_csv)) {
      md <- read.csv(geno_csv, stringsAsFactors = FALSE)
      derep$genotype <- md$Genotype[match(derep$accession, md$Accession)]
      derep$genotype[is.na(derep$genotype)] <- "backbone"
      kept_geno <- table(derep$genotype[derep$representative])
      cat("  retained by genotype (sidecar labels; 'backbone' = the 510-genome core):\n")
      print(kept_geno)
    }
    write.csv(derep[order(derep$cluster, -derep$completeness), ],
              out_derep, row.names = FALSE)
    cat("Wrote:", out_derep, "\n")

    idx <- sort(c(forced, pool[reps]))
  }

  n_dropped_taxa <- nrow(aln) - length(idx)
  cat(sprintf("Taxon selection: kept %d / %d sequences\n", length(idx), nrow(aln)))
  aln <- aln[idx, , drop = FALSE]
}

# --- Filter 4: re-apply site occupancy over the retained taxa ----------------
if (n_dropped_taxa > 0) {
  occ2 <- 1 - colSums(matrix(aln %in% bad_chars, nrow = nrow(aln))) / nrow(aln)
  keep2 <- occ2 >= min_occupancy
  cat(sprintf("Site filter (re-applied over %d retained taxa): kept %d / %d columns (%d now all-gap)\n",
              nrow(aln), sum(keep2), ncol(aln), sum(occ2 == 0)))
  aln <- aln[, keep2, drop = FALSE]
}

stopifnot(ncol(aln) >= min_sites, nrow(aln) >= 4)
cat(sprintf("Final alignment: %d taxa x %d sites\n", nrow(aln), ncol(aln)))

# --- Write FASTA (keeps accession headers exactly) ---------------------------
write.dna(as.DNAbin(aln), out_fasta, format = "fasta", colsep = "", nbcol = -1)
cat("Wrote:", out_fasta, "\n")
cat("Wrote:", out_occupancy, "\n")

# --- Filter 5: drop low-coverage genomes from the final alignment -------------
cov_final <- 1 - rowSums(matrix(aln %in% bad_chars, nrow = nrow(aln))) / ncol(aln)
low <- cov_final < final_taxon_cov
cat(sprintf("Coverage filter: dropped %d taxa below %.0f%% coverage: %s\n",
            sum(low), 100 * final_taxon_cov, paste(rownames(aln)[low], collapse = ", ")))
aln <- aln[!low, , drop = FALSE]
cat(sprintf("Analysed alignment: %d taxa x %d sites\n", nrow(aln), ncol(aln)))
write.dna(as.DNAbin(aln), out_final, format = "fasta", colsep = "", nbcol = -1)
cat("Wrote:", out_final, "\n")
