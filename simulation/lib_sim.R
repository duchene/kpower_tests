# Simulation recipe: how each alignment of the simulation study is generated.
#
# scenarios.csv gives the rep-1 parameters of every (scenario, length): model
# string, weights, log_sd (+H), n_nni (+T), spread (+R) and seeds. Every other
# rep uses the same parameters with the seeds stepped by 10,000 per rep:
#   seed(rep)       = seed(rep 1)       + (rep - 1) * 10000   (alignment)
#   tree_seeds(rep) = tree_seeds(rep 1) + (rep - 1) * 10000   (+H/+T class trees)
# Class trees (identical at every length for a given rep):
#   +H  every class: set.seed(tree_seed); branch lengths x exp(N(0, log_sd)),
#       then rescaled to the original total tree length.
#   +T  class 1 = the shared tree; class k > 1: set.seed(tree_seed);
#       phangorn::rNNI(tree, moves = n_nni).
# Alignments: +R one AliSim run on the shared tree; +H/+T one AliSim run per
# class (seed + class index, class sizes from class_sizes()), concatenated in
# class order.
#
# Simulator: IQ-TREE 3.1.4 AliSim. Reps 1-10 at L100-6000 were simulated with
# AliSim 2.4.0 from the same parameters and seeds (see README.md, Provenance).

suppressPackageStartupMessages(library(ape))

read_params <- function(path) {
  lines <- readLines(path)
  setNames(as.list(sub("^[^:]+:\\s*", "", lines)), sub(":.*", "", lines))
}
num_vec <- function(x) suppressWarnings(as.numeric(strsplit(x, ",")[[1]]))

# phangorn::rNNI without loading phangorn (its igraph dependency cannot load
# in the R container: libglpk missing). rNNI itself is plain R; the only
# compiled helper it reaches for a 20-taxon tree is allChildrenCPP, replaced by
# phangorn's own pure-R branch of allChildren(). Same phangorn 2.12.1 code.
rNNI <- local({
  lib <- dirname(find.package("ape"))
  pl  <- Find(function(d) dir.exists(file.path(d, "phangorn")), c(lib, .libPaths()))
  e   <- new.env(parent = asNamespace("ape"))
  invisible(lazyLoad(file.path(pl, "phangorn", "R", "phangorn"), envir = e))
  e$allChildren <- function(x) {
    parent <- x$edge[, 1]; children <- x$edge[, 2]
    res <- vector("list", max(x$edge))
    for (i in seq_along(parent)) res[[parent[i]]] <- c(res[[parent[i]]], children[i])
    res
  }
  for (f in c("rNNI", "Children")) { g <- e[[f]]; environment(g) <- e; e[[f]] <- g }
  e$rNNI
})

rf_dist <- function(a, b) as.integer(round(ape::dist.topo(unroot(a), unroot(b))))

# Class trees for one rep as Newick strings (written exactly as write.tree does).
make_class_trees <- function(fam, t0, tree_seeds, log_sd = NA, n_nni = NA) {
  lapply(tree_seeds, function(ts) {
    if (fam == "H") {
      set.seed(ts)
      tr <- t0
      el <- t0$edge.length * exp(rnorm(length(t0$edge.length), 0, log_sd))
      tr$edge.length <- el * sum(t0$edge.length) / sum(el)
    } else if (is.na(ts)) {
      tr <- t0
    } else {
      set.seed(ts)
      tr <- rNNI(t0, moves = n_nni)
    }
    tr
  })
}
tree_text <- function(tr) { f <- tempfile(); write.tree(tr, f); x <- readLines(f); unlink(f); x }

# Sites per class: round(w * L), any remainder to class 1 (L100/L1000 at K = 3
# are 34/33/33 and 334/333/333; confirmed 2026-11-13 by regenerating existing
# L100 and L1000 K = 3 alignments with AliSim 3.1.4, 0 mismatching sites).
class_sizes <- function(w, L) {
  n <- as.integer(round(w * L))
  n[1] <- L - sum(n[-1])
  n
}

# Rep-1 parameters of (scenario, length) from scenarios.csv, as a named list of
# strings. Columns that do not apply to the family are empty and dropped.
SCEN_TABLE <- read.csv(SCEN_CSV, colClasses = "character", na.strings = NULL)
template_params <- function(scen, L) {
  row <- SCEN_TABLE[SCEN_TABLE$scenario == scen & SCEN_TABLE$length == as.character(L), ]
  stopifnot(nrow(row) == 1)
  p <- as.list(row[setdiff(names(row), "scenario")])
  p <- p[nzchar(unlist(p))]
  c(p[c("type", "K", "tag", "length")], list(rep = 1L),
    p[setdiff(names(p), c("type", "K", "tag", "length"))])
}

# Parameters for (scenario, L, rep), following the existing scheme.
rep_params <- function(scen, L, rep) {
  p <- template_params(scen, L)
  step <- (rep - 1L) * 10000L
  p$rep  <- rep
  p$seed <- as.integer(p$seed) + step
  if (!is.null(p$tree_seeds)) {
    ts <- suppressWarnings(as.integer(strsplit(p$tree_seeds, ",")[[1]])) + step
    p$tree_seeds <- paste(ifelse(is.na(ts), "NA", ts), collapse = ",")
  }
  p
}

alisim_one <- function(model, tree, n_sites, prefix, seed) {
  res <- processx::run(IQTREE, c("--alisim", prefix, "-m", model, "-t", tree,
                                 "--length", n_sites, "--seed", seed, "--redo"),
                       error_on_status = FALSE)
  if (res$status != 0) stop("AliSim failed:\n", res$stdout, res$stderr)
}
read_phy <- function(path) {
  x  <- readLines(path); x <- x[nzchar(trimws(x))]
  hd <- as.integer(strsplit(trimws(x[1]), "\\s+")[[1]])
  sp <- strsplit(trimws(x[-1]), "\\s+")
  stopifnot(length(sp) == hd[1], all(lengths(sp) == 2))
  setNames(vapply(sp, `[`, "", 2), vapply(sp, `[`, "", 1))
}
concat_phy <- function(class_files, out) {
  cl <- lapply(class_files, read_phy)
  tx <- names(cl[[1]])
  for (c in cl) stopifnot(setequal(names(c), tx))
  seqs <- do.call(paste0, lapply(cl, function(c) c[tx]))
  writeLines(c(sprintf("%d %d", length(tx), nchar(seqs[1])), paste(tx, seqs)), out)
}

# Simulate one (scenario, L, rep) into dir: sim.phy, sim_params.txt and, for
# +H/+T, class_k_tree.nwk. Returns the parameter list written.
simulate_rep <- function(scen, L, rep, dir) {
  dir.create(dir, recursive = TRUE, showWarnings = FALSE)
  p   <- rep_params(scen, L, rep)
  fam <- substr(scen, 1, 1)
  K   <- as.integer(p$K)
  t0  <- read.tree(TEST_TREE)
  if (fam == "R") {
    alisim_one(p$model, TEST_TREE, L, file.path(dir, "sim"), p$seed)
  } else {
    ts  <- suppressWarnings(as.integer(strsplit(p$tree_seeds, ",")[[1]]))
    trs <- make_class_trees(fam, t0, ts,
                            log_sd = if (fam == "H") as.numeric(p$log_sd) else NA,
                            n_nni  = if (fam == "T") as.integer(p$n_nni) else NA)
    n_cls <- class_sizes(num_vec(p$weights), L)
    stopifnot(length(trs) == K, length(n_cls) == K)
    for (k in seq_len(K)) {
      tr <- file.path(dir, sprintf("class_%d_tree.nwk", k))
      writeLines(tree_text(trs[[k]]), tr)
      alisim_one(p$model, tr, n_cls[k], file.path(dir, sprintf("class_%d", k)), p$seed + k)
    }
    concat_phy(file.path(dir, sprintf("class_%d.phy", seq_len(K))), file.path(dir, "sim.phy"))
    unlink(file.path(dir, sprintf("class_%d.phy", seq_len(K))))
    if (fam == "T") p$RF_to_class1 <- paste(vapply(trs, rf_dist, 0L, b = trs[[1]]), collapse = ",")
  }
  p$tree <- basename(TEST_TREE)
  p$simulator <- paste("IQ-TREE", IQTREE_VERSION, "AliSim")
  writeLines(paste0(names(p), ": ", unlist(p)), file.path(dir, "sim_params.txt"))
  aln <- read_phy(file.path(dir, "sim.phy"))
  stopifnot(length(aln) == 20, all(nchar(aln) == L))
  invisible(p)
}
