# HBV gene and sub-region coordinates on AB014382.1, from public annotations.
#
# Sources (in empirical/annotation/refs/; the two public records are downloaded
# again if deleted):
#   AB014382.1  GenBank record (refs/AB014382.1_example_annotated_record.gb):
#               whole-ORF coordinates for P, S (= large envelope, L), C, and
#               the sequence the other annotations are mapped onto
#   NC_003977.2 NCBI RefSeq HBV genome (genotype D, ayw): separate CDS for the
#               L/M/S envelope proteins, preC signal peptide and core, and X.
#               Its start sites are lifted onto AB014382.1 through a mafft
#               pairwise alignment. Genotype D lacks 33 nt of preS1 just after
#               the L start codon, so 33 alignment columns have no RefSeq
#               position.
#   P12933      UniProt DPOL_HBVC3 (genotype C, 843 aa like AB014382.1 Pol):
#               TP, spacer and RT regions (HAMAP rule MF_04073). UniProt has no
#               RNase H region; it is taken as the rest of Pol after RT.
#
#   Rscript empirical/annotation/hbv_gene_annotation.R      (needs mafft; MAFFT_BIN)
#
# The kpower alignment was linearised at the NC_003977 origin, so alignment
# column 1 = NC_003977.2 position 1. AB014382.1 is ungapped in it, rotated
# against its GenBank numbering; the rotation is found here, not assumed.
#
# Output: data/empirical/annotation/hbv_features_AB014382.csv
#           one row per region; start/end in AB014382.1 GenBank numbering,
#           aln_start/aln_end in alignment columns. A region crossing the
#           origin has start > end.
#         data/empirical/annotation/hbv_alignment_coordinates.csv
#           per alignment column: AB014382.1 and NC_003977.2 positions (NA
#           where NC_003977.2, genotype D, lacks the preS1 33 nt)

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

fetch <- function(url, file) {
  path <- file.path(refs, file)
  if (!file.exists(path)) utils::download.file(url, path, quiet = TRUE)
  path
}
refseq_gb <- fetch(paste0("https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi",
                          "?db=nuccore&id=NC_003977.2&rettype=gbwithparts&retmode=text"),
                   "NC_003977.2.gb")
uniprot   <- fetch("https://rest.uniprot.org/uniprotkb/P12933.txt", "P12933.txt")
ab_gb     <- file.path(refs, "AB014382.1_example_annotated_record.gb")
kp_aln    <- file.path(aln_dir, "hbv.fasta")

# --- GenBank parsing ----------------------------------------------------------
gb_seq <- function(path) {
  x <- readLines(path)
  toupper(gsub("[^a-z]", "", paste(x[(grep("^ORIGIN", x) + 1):length(x)],
                                   collapse = "")))
}

# Features of one key as (location string, qualifier text) pairs.
gb_features <- function(path, key) {
  x <- readLines(path)
  x <- x[(grep("^FEATURES", x) + 1):(grep("^ORIGIN", x) - 1)]
  starts <- grep("^     \\S", x)
  ends   <- c(starts[-1] - 1, length(x))
  out <- lapply(seq_along(starts), function(i) {
    blk <- x[starts[i]:ends[i]]
    if (trimws(substr(blk[1], 6, 21)) != key) return(NULL)
    qual <- grep("^ +/", blk)[1]
    loc_lines <- if (is.na(qual)) blk else blk[seq_len(qual - 1)]
    loc <- gsub("\\s", "", paste(substring(loc_lines, 22), collapse = ""))
    data.frame(loc = loc, text = paste(blk, collapse = " "))
  })
  do.call(rbind, out)
}

# First and last base of a location like join(2850..3182,1..837).
loc_ends <- function(loc) {
  n <- as.numeric(regmatches(loc, gregexpr("[0-9]+", loc))[[1]])
  c(start = n[1], end = n[length(n)])
}

feature_ends <- function(path, key, pattern) {
  f <- gb_features(path, key)
  hit <- f[grepl(pattern, f$text), ]
  stopifnot(nrow(hit) == 1)
  loc_ends(hit$loc)
}

# --- AB014382.1 in alignment-column order -----------------------------------
ab_seq  <- gb_seq(ab_gb)
ref_seq <- gb_seq(refseq_gb)
GENOME  <- nchar(ab_seq)
wrap    <- function(p) (p - 1) %% GENOME + 1

fa_lines <- readLines(kp_aln)
hdr <- grep("^>", fa_lines)
row <- which(sub("^>(\\S+).*", "\\1", fa_lines[hdr]) == "AB014382.1")
ab_row <- toupper(paste(fa_lines[(hdr[row] + 1):(c(hdr, length(fa_lines) + 1)[row + 1] - 1)],
                        collapse = ""))
stopifnot(!grepl("-", ab_row), nchar(ab_row) == GENOME)
# alignment column = AB014382.1 position + shift (mod GENOME)
shift <- Filter(function(k) substring(paste0(ab_seq, ab_seq), GENOME - k + 1,
                                      2 * GENOME - k) == ab_row, 0:(GENOME - 1))
stopifnot(length(shift) == 1)
to_col <- function(p) wrap(p + shift)
to_ab  <- function(col) wrap(col - shift)
message(sprintf("alignment column = AB014382.1 position + %d", shift))

# --- Lift RefSeq coordinates onto the alignment ---------------------------------
# Aligned in alignment-column order, which shares the RefSeq origin, so the
# two linear sequences start and end at the same place.
fa <- tempfile(fileext = ".fasta")
writeLines(c(">NC_003977.2", ref_seq, ">AB014382.1", ab_row), fa)
aln <- processx::run(mafft, c("--quiet", "--globalpair", "--maxiterate", "1000", fa))$stdout
aln <- strsplit(aln, ">")[[1]][-1]
aln <- setNames(vapply(aln, function(s) toupper(paste(strsplit(s, "\n")[[1]][-1],
                                                      collapse = "")), ""),
                vapply(aln, function(s) strsplit(s, "\n")[[1]][1], ""))
col_of <- function(s) cumsum(strsplit(s, "")[[1]] != "-")
ref_pos <- col_of(aln[["NC_003977.2"]])
ab_col  <- col_of(aln[["AB014382.1"]])
ref_gap <- strsplit(aln[["NC_003977.2"]], "")[[1]] == "-"
ab_gap  <- strsplit(aln[["AB014382.1"]], "")[[1]] == "-"
# NC_003977.2 position at each alignment column (NA inside a RefSeq gap).
nc_at_col <- rep(NA_integer_, GENOME)
nc_at_col[ab_col[!ab_gap]] <- ifelse(ref_gap[!ab_gap], NA, ref_pos[!ab_gap])

# NC_003977.2 position -> AB014382.1 position
lift <- function(p) {
  col <- which(ref_pos == p & !ref_gap)
  stopifnot(length(col) == 1, !ab_gap[col])
  to_ab(ab_col[col])
}

# --- Assemble regions ---------------------------------------------------------
codon <- function(p) substring(paste0(ab_seq, ab_seq), p, p + 2)

P <- feature_ends(ab_gb, "CDS", '/gene="P"')
L <- feature_ends(ab_gb, "CDS", '/gene="S"')
C <- feature_ends(ab_gb, "CDS", '/gene="C"')

L_start    <- lift(feature_ends(refseq_gb, "CDS", "large envelope")[["start"]])
stopifnot(L_start == L[["start"]])
M_start    <- lift(feature_ends(refseq_gb, "CDS", "middle envelope")[["start"]])
S_start    <- lift(feature_ends(refseq_gb, "CDS", "small envelope")[["start"]])
core_start <- lift(feature_ends(refseq_gb, "CDS", '/product="capsid protein"')[["start"]])
X          <- vapply(feature_ends(refseq_gb, "CDS", '/gene="X"'), lift, numeric(1))

# Pol regions, aa -> nt from the AB014382.1 Pol start.
up <- readLines(uniprot)
up_len <- as.numeric(sub(".*\\s([0-9]+) AA\\..*", "\\1", up[1]))
pol_len <- ((P[["end"]] - P[["start"]]) %% GENOME + 1) / 3 - 1
stopifnot(up_len == pol_len)
up_region <- function(name) {
  i <- grep(paste0('/note="', name), up, fixed = FALSE)
  stopifnot(length(i) == 1)
  as.numeric(regmatches(up[i - 1], gregexpr("[0-9]+", up[i - 1]))[[1]])
}
aa_nt <- function(aa) c(wrap(P[["start"]] + 3 * (aa[1] - 1)),
                        wrap(P[["start"]] + 3 * aa[2] - 1))
tp     <- up_region("Terminal protein domain")
spacer <- up_region("Spacer")
rt     <- up_region("Polymerase/reverse transcriptase domain")
rnaseh <- c(rt[2] + 1, pol_len)

feat <- data.frame(
  gene  = c("P", "P", "P", "P", "S", "S", "S", "X", "C", "C"),
  label = c("TP", "spacer", "RT", "RNase H", "preS1", "preS2", "S", "X",
            "preC", "core"),
  start = c(aa_nt(tp)[1], aa_nt(spacer)[1], aa_nt(rt)[1], aa_nt(rnaseh)[1],
            L[["start"]], M_start, S_start, X[["start"]], C[["start"]], core_start),
  end   = c(aa_nt(tp)[2], aa_nt(spacer)[2], aa_nt(rt)[2], P[["end"]],
            wrap(M_start - 1), wrap(S_start - 1), L[["end"]], X[["end"]],
            core_start - 1, C[["end"]]),
  source = c(rep("UniProt P12933 (HAMAP MF_04073)", 3),
             "UniProt P12933: Pol after RT",
             "NC_003977.2 lifted", "NC_003977.2 lifted", "NC_003977.2 lifted",
             "NC_003977.2 lifted", "AB014382.1", "NC_003977.2 lifted"))
# Pol, S and core region ends that are ORF ends include the stop codon.
feat$start_codon <- codon(feat$start)

stopifnot(all(feat$start_codon[feat$label %in% c("TP", "preS1", "preS2", "S", "X",
                                                 "preC", "core")] == "ATG"))

feat$aln_start <- to_col(feat$start)
feat$aln_end   <- to_col(feat$end)
print(feat, row.names = FALSE)
write.csv(feat, file.path(out, "hbv_features_AB014382.csv"), row.names = FALSE)

coords <- data.frame(aln_col = seq_len(GENOME), ab014382_pos = to_ab(seq_len(GENOME)),
                     nc003977_pos = nc_at_col)
write.csv(coords, file.path(out, "hbv_alignment_coordinates.csv"), row.names = FALSE)
message(sprintf("columns equal to their NC_003977.2 position: %d of %d; no NC_003977.2 position: %d",
                sum(coords$nc003977_pos == coords$aln_col, na.rm = TRUE), GENOME,
                sum(is.na(coords$nc003977_pos))))
