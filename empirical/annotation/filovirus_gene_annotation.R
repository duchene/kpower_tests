# Filovirus gene coordinates on the kpower alignment columns.
#
# The filovirus alignments are Gblocks-filtered (empirical/prep/filovirus_01b_gblocks_filter.R),
# so alignment columns are not genome positions. For each clade the RefSeq
# genome is added to the kpower alignment with
#   mafft --add --keeplength --mapout
# which keeps the alignment's columns and records the column of every
# reference base (or none, where Gblocks removed the block). Each CDS is then
# placed on the columns its retained bases occupy.
#
#   marburg  NC_001608.4  Marburg virus Musoke (Kenya, 1980; = DQ217792)
#   ebola    NC_002549.1  Zaire ebolavirus (Mayinga)
#
# Where a gene has several CDS features (Ebola GP: GP, sGP, ssGP), the longest
# span is used.
#
# Only the Marburg table is used (analysis/08_gene_map.R): the Orthoebolavirus
# +T K_best is 1, so there are no tree classes to map.
#
#   Rscript empirical/annotation/filovirus_gene_annotation.R [marburg|ebola]
#                                   (default: marburg; needs mafft, MAFFT_BIN)
#
# The RefSeq record is kept in empirical/annotation/refs/ and downloaded again
# if deleted.
#
# Output (data/empirical/annotation/):
#   <clade>_features.csv               gene, label, start, end (RefSeq),
#                                      aln_start, aln_end (alignment columns)
#   <clade>_alignment_coordinates.csv  aln_col, ref_pos

HERE <- local({
  f <- sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE))
  if (length(f)) dirname(normalizePath(f)) else getwd()
})
ROOT  <- dirname(dirname(HERE))                         # repository root
refs  <- file.path(HERE, "refs")                        # downloaded reference records
out   <- file.path(ROOT, "data", "empirical", "annotation")
aln_dir <- file.path(ROOT, "empirical", "run", "data")  # the final alignments
mafft <- Sys.getenv("MAFFT_BIN", "mafft")
dir.create(refs, showWarnings = FALSE)
dir.create(out, recursive = TRUE, showWarnings = FALSE)

CLADES <- list(marburg = "NC_001608.4", ebola = "NC_002549.1")
clades <- local({ a <- commandArgs(TRUE); if (length(a)) a else "marburg" })
stopifnot(all(clades %in% names(CLADES)))

# --- GenBank parsing ----------------------------------------------------------
gb_seq <- function(path) {
  x <- readLines(path)
  toupper(gsub("[^a-z]", "", paste(x[(grep("^ORIGIN", x) + 1):length(x)],
                                   collapse = "")))
}

# CDS features as (gene, first base, last base).
gb_cds <- function(path) {
  x <- readLines(path)
  x <- x[(grep("^FEATURES", x) + 1):(grep("^ORIGIN", x) - 1)]
  starts <- grep("^     \\S", x)
  ends   <- c(starts[-1] - 1, length(x))
  out <- lapply(seq_along(starts), function(i) {
    blk <- x[starts[i]:ends[i]]
    if (trimws(substr(blk[1], 6, 21)) != "CDS") return(NULL)
    qual <- grep("^ +/", blk)[1]
    loc  <- gsub("\\s", "", paste(substring(blk[seq_len(qual - 1)], 22), collapse = ""))
    n    <- as.numeric(regmatches(loc, gregexpr("[0-9]+", loc))[[1]])
    gene <- sub('.*/gene="([^"]+)".*', "\\1", paste(blk, collapse = " "))
    data.frame(gene = gene, start = n[1], end = n[length(n)])
  })
  do.call(rbind, out)
}

annotate <- function(clade) {
  acc <- CLADES[[clade]]
  gb  <- file.path(refs, paste0(acc, ".gb"))
  if (!file.exists(gb))
    utils::download.file(paste0("https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi",
                                "?db=nuccore&id=", acc, "&rettype=gbwithparts&retmode=text"),
                         gb, quiet = TRUE)
  aln <- file.path(aln_dir, paste0(clade, ".fasta"))

  # --- Reference -> alignment column map ----------------------------------------
  tmp <- tempfile()
  dir.create(tmp)
  ref_fa <- file.path(tmp, "ref.fasta")
  writeLines(c(paste0(">", acc), gb_seq(gb)), ref_fa)
  processx::run(mafft, c("--quiet", "--add", ref_fa, "--keeplength", "--mapout", aln),
                stdout = file.path(tmp, "added.fasta"))
  m <- read.csv(paste0(ref_fa, ".map"), comment.char = "#", header = FALSE,
                strip.white = TRUE, skip = 1, col.names = c("base", "ref_pos", "aln_col"))
  m <- m[m$aln_col != "-", ]
  m$aln_col <- as.integer(m$aln_col)
  stopifnot(!is.unsorted(m$aln_col, strictly = TRUE))
  coords <- m[, c("aln_col", "ref_pos")]
  write.csv(coords, file.path(out, paste0(clade, "_alignment_coordinates.csv")),
            row.names = FALSE)

  # --- CDS -> alignment columns ---------------------------------------------------
  cds <- gb_cds(gb)
  cds <- do.call(rbind, lapply(split(cds, cds$gene), function(g)
    g[which.max(g$end - g$start), ]))
  cds <- cds[order(cds$start), ]
  cds$label     <- cds$gene
  cds$aln_start <- vapply(cds$start, function(p) min(coords$aln_col[coords$ref_pos >= p]), 0L)
  cds$aln_end   <- vapply(cds$end,   function(p) max(coords$aln_col[coords$ref_pos <= p]), 0L)
  cds$kept_nt   <- vapply(seq_len(nrow(cds)), function(i)
    sum(coords$ref_pos >= cds$start[i] & coords$ref_pos <= cds$end[i]), 0L)
  cds$source <- acc
  cds <- cds[, c("gene", "label", "start", "end", "aln_start", "aln_end", "kept_nt", "source")]
  message(clade, ": ", nrow(coords), " alignment columns mapped to ", acc)
  print(cds, row.names = FALSE)
  write.csv(cds, file.path(out, paste0(clade, "_features.csv")), row.names = FALSE)
}

for (cl in clades) annotate(cl)
