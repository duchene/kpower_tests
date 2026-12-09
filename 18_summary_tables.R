# kpower simulation tests -- Step 18: summary tables
#
# Three CSV tables, written to tables/:
#
#   simulation_results.csv  one row per scenario x sequence length (72 rows):
#       the numbers behind abc_heatmaps (15) and ic_heatmaps (17).
#         rf_norm_mean       mean normalised RF distance to the true tree (11),
#                            as in abc_heatmaps: rf_sel for +R/+H, rf for +T
#         correct_<IC>       proportion of reps where <IC> selected the
#                            simulation model, correct family AND K (03)
#         power_mean/median  kpower power for the BIC-selected model (14)
#
#   empirical_results.csv   one row per dataset x family (12 rows), from the
#       empirical run bundle (hpc_empirical_ml by default, as
#       empirical_ic_rank.R): K_best, fit and power under BIC, the primary
#       criterion, plus where that fit ranks among every family x K fit in
#       the dataset. The AIC / AICc K_best are listed for reference; their
#       power is given only where K_best equals the BIC one, because every
#       bootstrap replicate was simulated from the BIC K_best model (see
#       power_all in ?kpower).
#
#   data_sources.csv        one row per empirical dataset: where the alignment
#       came from and how it was curated. Dimensions are read from the
#       alignment files; the provenance text is transcribed from the
#       preparation scripts and READMEs named in the `documented_in` column.
#
#   hbv_raw_accessions.csv        one row per sequence in the raw sets the
#   filovirus_raw_accessions.csv  curation started from (3,335 HBV genomes;
#       854 NCBI Virus Filoviridae records): GenBank accession, description,
#       ungapped length, and whether the sequence is in the final alignment.
#       Written only when the raw FASTA files are present.
#
# Input : <results>/rf_dist.csv, correct_by_ic.csv, max_power.csv
#         <run>/results/<dataset>_survey.rds, <run>/data/<alignment>
#         ../hbv/hbv_clean_dedup_relin_aligned_with_recombinants.fasta,
#         ../hbv/recombinant_new_sequences_metadata.csv,
#         ../hbv_kpower/data/hbv_filtered.fasta,
#         alignments/filovirus/ncbi_virus_filoviridae.fasta
# Output: tables/{simulation_results,empirical_results,data_sources,
#                 hbv_raw_accessions,filovirus_raw_accessions}.csv
#
#   KPOWER_RESULTS_DIR=results_r100_sims Rscript 18_summary_tables.R

SCRIPT_DIR <- tryCatch(
  dirname(normalizePath(sys.frame(1)$ofile, mustWork = FALSE)),
  error = function(e) getwd()
)
OUT_BASE <- local({
  o <- Sys.getenv("KPOWER_RESULTS_DIR", "results")
  if (startsWith(o, "/")) o else file.path(SCRIPT_DIR, o)
})
RUN     <- Sys.getenv("KPOWER_EMP_RUN", "hpc_empirical_ml")
EMP     <- file.path(SCRIPT_DIR, RUN)
TAB_DIR <- file.path(SCRIPT_DIR, "tables")
dir.create(TAB_DIR, showWarnings = FALSE)

ICS  <- c("BIC", "AIC", "AICc")
FAMS <- c("+R", "+H", "+T")
put <- function(d, name) {
  write.csv(d, file.path(TAB_DIR, name), row.names = FALSE, na = "")
  message("  tables/", name, "  (", nrow(d), " rows)")
}

# --- Simulation results ---------------------------------------------------
for (f in c("rf_dist.csv", "correct_by_ic.csv", "max_power.csv"))
  if (!file.exists(file.path(OUT_BASE, f)))
    stop("Missing ", f, " in ", OUT_BASE,
         " -- run 03_plot_power.R, 11_rf_heatmap.R and 14_max_power_heatmap.R first.")

N_TIPS <- 20                       # alignments/test_tree.nwk
RF_MAX <- 2 * (N_TIPS - 3)
KEY    <- c("true_type", "true_K", "tag", "seq_length")
by_scenario <- function(d, value, fun, name) {
  out <- aggregate(d[value], d[KEY], FUN = fun)
  names(out)[names(out) == value] <- name
  out
}

rf  <- read.csv(file.path(OUT_BASE, "rf_dist.csv"), stringsAsFactors = FALSE)
# Same RF as abc_heatmaps (15): +R/+H use the tree from the within-family
# BIC-selected fit (rf_sel), +T the top-weighted MAST tree vs the nearest
# class tree (rf). Not the K = 1 tree for +R/+H.
if (!"rf_sel" %in% names(rf))
  stop("rf_dist.csv has no rf_sel column -- rerun 11_rf_heatmap.R.")
rf$rf_norm <- ifelse(rf$true_type == "+T", rf$rf, rf$rf_sel) / RF_MAX
rf <- rf[!is.na(rf$rf_norm), ]
cbi <- read.csv(file.path(OUT_BASE, "correct_by_ic.csv"), stringsAsFactors = FALSE)
cbi$ok <- as.numeric(cbi$correct_family & cbi$correct_K)
mp  <- read.csv(file.path(OUT_BASE, "max_power.csv"), stringsAsFactors = FALSE)

parts <- c(
  list(by_scenario(cbi[cbi$ic == "BIC", ], "ok", length, "n_reps"),
       by_scenario(rf, "rf_norm", mean, "rf_norm_mean")),
  lapply(ICS, function(ic)
    by_scenario(cbi[cbi$ic == ic, ], "ok", mean, paste0("correct_", ic))),
  list(by_scenario(mp, "power", mean,   "power_mean"),
       by_scenario(mp, "power", median, "power_median")))
sim <- Reduce(function(a, b) merge(a, b, by = KEY), parts)
sim <- sim[order(match(sim$true_type, FAMS), sim$true_K,
                 match(sim$tag, c("sep", "close")), sim$seq_length), ]
num <- vapply(sim, is.double, logical(1))
sim[num] <- lapply(sim[num], round, 3)
names(sim)[match(KEY, names(sim))] <- c("family", "K", "classes", "seq_length")
put(sim, "simulation_results.csv")

# --- Empirical results ----------------------------------------------------
DATASETS <- list(
  rum     = list(label = "Ruminant mitogenomes",              file = "rum.phy"),
  hbv     = list(label = "Hepatitis B virus",                 file = "hbv.fasta"),
  ebola   = list(label = "Orthoebolavirus",                   file = "ebola.fasta"),
  marburg = list(label = "Orthomarburgvirus + Mengla/Dehong", file = "marburg.fasta"))

# taxa x sites, read straight from the alignment the run used.
aln_dim <- function(path) {
  l <- readLines(path, warn = FALSE)
  if (grepl("\\.phy$", path))
    return(as.integer(strsplit(trimws(l[1]), "\\s+")[[1]][1:2]))
  h <- which(startsWith(l, ">"))
  end <- if (length(h) > 1) h[2] - 1L else length(l)
  c(length(h), sum(nchar(gsub("\\s", "", l[(h[1] + 1L):end]))))
}
dims <- lapply(DATASETS, function(d) aln_dim(file.path(EMP, "data", d$file)))

emp <- do.call(rbind, lapply(names(DATASETS), function(nm) {
  s <- readRDS(file.path(EMP, "results", paste0(nm, "_survey.rds")))
  stopifnot(identical(s$ic, "BIC"))      # the columns below assume BIC primary
  # Every family x K fit in the dataset, ranked by BIC (1 = best).
  all_fits <- do.call(rbind, lapply(FAMS, function(mt)
    data.frame(family = mt, s$families[[mt]]$empirical)))
  all_fits$rank <- rank(all_fits$BIC, ties.method = "min")
  do.call(rbind, lapply(FAMS, function(mt) {
    f  <- s$families[[mt]]; pa <- f$power_all
    stopifnot(pa$BIC$K_best == f$K_best)
    fit <- all_fits[all_fits$family == mt & all_fits$K == f$K_best, ]
    # Power under AIC / AICc is only a power when the replicates were
    # simulated from that criterion's own K_best, i.e. when it equals BIC's.
    other <- function(ic) if (pa[[ic]]$K_best == f$K_best) pa[[ic]]$power else NA
    data.frame(
      dataset = DATASETS[[nm]]$label, taxa = dims[[nm]][1], sites = dims[[nm]][2],
      family = mt, K_best_BIC = f$K_best,
      lnL = round(fit$lnL, 2), df = fit$df, BIC = round(fit$BIC, 2),
      delta_BIC = round(fit$BIC - min(all_fits$BIC), 2),
      BIC_rank = fit$rank, n_fits = nrow(all_fits),
      best_overall = fit$rank == 1,
      power_BIC = round(pa$BIC$power, 3), n_rep = pa$BIC$n_rep,
      K_best_AIC  = pa$AIC$K_best,  power_AIC  = round(other("AIC"), 3),
      K_best_AICc = pa$AICc$K_best, power_AICc = round(other("AICc"), 3),
      stringsAsFactors = FALSE)
  }))
}))
put(emp, "empirical_results.csv")

# --- Data sources ---------------------------------------------------------
FILO_SOURCE <- paste(
  "NCBI Virus download of Filoviridae genomes (854 sequences;",
  "alignments/filovirus/ncbi_virus_filoviridae.fasta)")
FILO_STEPS <- paste(
  "records flagged mutant / unverified / synthetic / vaccine / recombinant",
  "removed; sequences >= 95% of the longest in their lineage kept and",
  "subsampled per lineage; MAFFT alignment; sequences fewer than 50",
  "substitutions from one already kept removed; realigned; Gblocks block",
  "selection with default (strict) settings")
src <- data.frame(
  dataset = vapply(DATASETS, `[[`, character(1), "label"),
  taxa    = vapply(dims, `[`, integer(1), 1),
  sites   = vapply(dims, `[`, integer(1), 2),
  source  = c(
    paste("Ruminant mitogenome alignment of Chen et al. (2019) Science",
          "364:eaav6202, doi:10.1126/science.aav6202 -- 51 ruminants plus an",
          "outgroup, 52 taxa x 10,737 sites",
          "(rum/data/rum.mitogenome.aln.phy)."),
    paste("HBV Pacific recombinant-inclusive dataset: 3,335 genomes x 4,404",
          "columns, anchored to NC_003977. 510 curated backbone genomes",
          "(including the 18 French Polynesia focal genomes,",
          "OR250045-OR250062) plus 2,825 complete GenBank genomes of",
          "genotypes B, E, G and I."),
    FILO_SOURCE, FILO_SOURCE),
  curation = c(
    paste("Outgroup (Orcinus orca) removed and taxon names corrected; the",
          "column filter (> 20% gap / ambiguous) removed no sites."),
    paste("Columns with >= 50% occupancy kept; greedy (CD-HIT-style)",
          "dereplication at 96% identity, giving 101 genomes; occupancy",
          "filter repeated on the retained genomes; 3 genomes with < 50%",
          "coverage removed (X75660.1, X75661.1, X75662.1)."),
    paste0("Sudan, Bundibugyo, Reston, Bombali, Tai Forest and Zaire lineages: ",
           FILO_STEPS, "."),
    paste0("Marburg / Ravn, Mengla and Dehong lineages: ", FILO_STEPS, ".")),
  sequence_names = c("species names", "GenBank accessions",
                     "GenBank accessions", "GenBank accessions"),
  alignment_file = file.path(RUN, "data",
                             vapply(DATASETS, `[[`, character(1), "file")),
  documented_in = c(
    "Chen et al. (2019); rum/scripts/clean_alignment.R",
    "hbv/README_SHARE_with_recombinants.md; hbv_kpower/scripts/01_filter_alignment.R",
    "filovirus_01_prep_alignment.R; filovirus_01b_gblocks_filter.R",
    "filovirus_01_prep_alignment.R; filovirus_01b_gblocks_filter.R"),
  stringsAsFactors = FALSE, row.names = NULL)
put(src, "data_sources.csv")

# --- Raw sequence sets (accession lists) ------------------------------------
# Header line -> accession (first token) and the description after it;
# length = unambiguous-or-ambiguous bases, i.e. everything but gaps.
read_fasta <- function(path) {
  l <- readLines(path, warn = FALSE)
  h <- which(startsWith(l, ">"))
  end <- c(h[-1] - 1L, length(l))
  desc <- sub("^>", "", l[h])
  len <- vapply(seq_along(h), function(i)
    sum(nchar(gsub("[-.?[:space:]]", "", l[(h[i] + 1L):end[i]]))), numeric(1))
  data.frame(accession   = sub("[[:space:]|].*$", "", desc),
             description = trimws(sub("^[^[:space:]|]+[[:space:]|]*", "", desc)),
             length_bp   = len, stringsAsFactors = FALSE)
}
ids <- function(path) read_fasta(path)$accession
yes <- function(x) ifelse(x, "yes", "no")

HBV_RAW  <- file.path(SCRIPT_DIR, "..", "hbv",
                      "hbv_clean_dedup_relin_aligned_with_recombinants.fasta")
HBV_META <- file.path(SCRIPT_DIR, "..", "hbv", "recombinant_new_sequences_metadata.csv")
HBV_DEREP <- file.path(SCRIPT_DIR, "..", "hbv_kpower", "data", "hbv_filtered.fasta")
if (all(file.exists(HBV_RAW, HBV_META, HBV_DEREP))) {
  hbv  <- read_fasta(HBV_RAW)
  meta <- read.csv(HBV_META, stringsAsFactors = FALSE)
  m    <- match(hbv$accession, meta$Accession_Versioned)
  stopifnot(!anyDuplicated(hbv$accession), !anyNA(match(meta$Accession_Versioned, hbv$accession)))
  final <- ids(file.path(EMP, "data", DATASETS$hbv$file))
  derep <- ids(HBV_DEREP)
  stopifnot(all(final %in% derep), all(derep %in% hbv$accession))
  hbv_tab <- data.frame(
    accession = hbv$accession,
    # The 510 backbone genomes have no entry in the added-genome metadata.
    subset = ifelse(is.na(m), "curated backbone", "added complete genome"),
    # NCBI query term the added genome was retrieved under -- not a
    # re-genotyping (see hbv/README_SHARE_with_recombinants.md, section 4b).
    genotype_query = ifelse(is.na(m), NA, meta$Genotype[m]),
    length_bp = hbv$length_bp,
    description = ifelse(is.na(m), NA, meta$Description[m]),
    retained_after_dereplication = yes(hbv$accession %in% derep),
    in_final_alignment = yes(hbv$accession %in% final),
    stringsAsFactors = FALSE)
  put(hbv_tab, "hbv_raw_accessions.csv")
} else message("  (raw HBV files not found; hbv_raw_accessions.csv skipped)")

FILO_RAW <- file.path(SCRIPT_DIR, "alignments", "filovirus", "ncbi_virus_filoviridae.fasta")
if (file.exists(FILO_RAW)) {
  filo <- read_fasta(FILO_RAW)
  stopifnot(!anyDuplicated(filo$accession))
  used <- lapply(c(ebola = "ebola", marburg = "marburg"), function(nm)
    ids(file.path(EMP, "data", DATASETS[[nm]]$file)))
  stopifnot(all(unlist(used) %in% filo$accession))
  filo$final_alignment <- ifelse(filo$accession %in% used$ebola, DATASETS$ebola$label,
                          ifelse(filo$accession %in% used$marburg, DATASETS$marburg$label, NA))
  put(filo, "filovirus_raw_accessions.csv")
} else message("  (raw filovirus FASTA not found; filovirus_raw_accessions.csv skipped)")
