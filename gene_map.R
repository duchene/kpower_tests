# Gene map with the MAST alignment windows, inferred tree classes and the
# +T/+H/+R mixture-class posteriors, for one empirical dataset.
#
# Two figures on alignment columns:
#   <dataset>_gene_map           one panel, three rows:
#     Alignment windows  the K_max equal windows kpower split the alignment
#                        into, one candidate tree each. A window whose tree is
#                        in the +T K_best tree set is coloured by its tree
#                        class; the rest are grey. Labels are window numbers.
#     Genes              protein-coding regions (and sub-regions, for HBV)
#     Inferred model     +T tree class with the highest posterior averaged
#     class              over a window of SMOOTH sites (circular for HBV).
#                        Per-site MAP calls are too noisy to read; they are
#                        kept in site_classes.csv.
#   <dataset>_gene_map_mixtures  the same panel above +T, +H and +R tracks,
#                        each stacking that family's K_best class posteriors
#                        averaged over the same window.
#
# Inputs (KPOWER_EMP_RUN bundle, default hpc_empirical_ml; IQ-TREE 3.1.4): the K_best empirical fits'
# .siteprob files, the +T K_best tree set and the per-window treefiles, which
# are matched to the tree set by Newick string. Window bounds are recomputed as
# in kpower:::split_alignment_windows(). The +R K_best fit wrote no site output,
# so it is re-evaluated with its rates, weights and tree fixed (-blfix -wspr),
# which reproduces the fit's lnL; cached in the results directory.
#
# Gene coordinates come from hbv_gene_annotation.R (HBV) or
# filovirus_gene_annotation.R (marburg, ebola); run those first.
#
#   Rscript gene_map.R [hbv|marburg|ebola]     (default: hbv)
#
# Output: figures/<dataset>/<dataset>_gene_map_<tag>{,_mixtures}.{pdf,svg,png}
#         results/<dataset>_gene_map_<tag>/site_classes.csv, mast_windows.csv,
#           plots.rds (the two ggplot objects, for gene_map_combined.R)

source("00_plot_theme.R")

root    <- Sys.getenv("KPOWER_ROOT", "/home/rachel/kpower")
# Empirical run bundle (KPOWER_EMP_RUN); outputs carry its suffix, e.g. _ml.
run     <- Sys.getenv("KPOWER_EMP_RUN", "hpc_empirical_ml")
tag     <- sub("^hpc_empirical_", "", run)
run_dir <- file.path(root, "kpower_tests", run)
filo    <- file.path(root, "kpower_tests", "alignments", "filovirus", "annotation_download")

# Per-dataset settings. lanes: gene -> lane (top lane = highest). names:
# "outside" puts gene names left of the gene in bold italic and labels only
# sub-regions inside; "inside" labels each gene inside its box. SMOOTH is
# about 1.5% of the alignment.
DATASETS <- list(
  hbv = list(
    features = file.path(root, "hbv", "annotation_download", "hbv_features_AB014382.csv"),
    coords   = file.path(root, "hbv", "annotation_download", "hbv_alignment_coordinates.csv"),
    lanes = c(P = 3, S = 2, X = 2, C = 1), names = "outside", below = "preC",
    circular = TRUE, smooth = 51, grid = seq(500, 3000, 500),
    height = c(map = 2.2, mixtures = 5.2)),
  marburg = list(
    features = file.path(filo, "marburg_features.csv"),
    coords   = file.path(filo, "marburg_alignment_coordinates.csv"),
    lanes = NULL, names = "inside", below = character(0),
    circular = FALSE, smooth = 251, grid = seq(2000, 16000, 2000),
    height = c(map = 1.75, mixtures = 4.75)),
  ebola = list(
    features = file.path(filo, "ebola_features.csv"),
    coords   = file.path(filo, "ebola_alignment_coordinates.csv"),
    lanes = NULL, names = "inside", below = character(0),
    circular = FALSE, smooth = 251, grid = seq(2000, 14000, 2000),
    height = c(map = 1.75, mixtures = 4.75)))

dataset <- local({ a <- commandArgs(TRUE); if (length(a)) a[1] else "hbv" })
cfg <- DATASETS[[dataset]]
if (is.null(cfg)) stop("unknown dataset: ", dataset)

res_dir <- file.path(run_dir, "results", dataset)
mast    <- file.path(res_dir, "family_T", "survey_runs", "survey_T_linked")
aln     <- file.path(run_dir, "data", paste0(dataset, ".fasta"))
out_dir <- file.path(root, "kpower_tests", "results", paste0(dataset, "_gene_map_", tag))
fig_dir <- file.path(root, "kpower_tests", "figures", dataset)
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(fig_dir, recursive = TRUE, showWarnings = FALSE)

# KPOWER_SMOOTH overrides the window (odd; 1 = raw per-site posteriors). Such
# runs write suffixed files, so the default figures are kept.
smooth_env <- Sys.getenv("KPOWER_SMOOTH")
SMOOTH <- if (nzchar(smooth_env)) as.integer(smooth_env) else cfg$smooth
stopifnot(SMOOTH %% 2 == 1)
sfx <- if (!nzchar(smooth_env)) "" else if (SMOOTH == 1) "_nosmooth" else paste0("_w", SMOOTH)

k_best_of <- function(f)
  read.csv(file.path(res_dir, paste0("family_", f), "survey_comparison.csv"))$K_best
k_best <- k_best_of("T")
fit <- file.path(mast, "mast_fits", paste0("empirical_K", k_best),
                 paste0("empirical_K", k_best))
fit_of <- function(f) {
  if (f == "T") return(fit)
  k <- k_best_of(f)
  file.path(res_dir, paste0("family_", f), "survey_runs",
            paste0("survey_", f, "_linked"), "empirical", paste0("empirical_K", k),
            paste0("empirical_K", k))
}

nums <- function(s) as.numeric(regmatches(s, gregexpr("[0-9]+\\.?[0-9]*(e-?[0-9]+)?", s))[[1]])
weights <- nums(sub(".*:", "", grep("^Tree weights", readLines(paste0(fit, ".iqtree")),
                                    value = TRUE)))

r_siteprob <- function() {
  prefix <- file.path(out_dir, paste0("R", k_best_of("R")))
  if (!file.exists(paste0(prefix, ".siteprob"))) {
    rep_r <- readLines(paste0(fit_of("R"), ".iqtree"))
    gtr <- vapply(c("A-C", "A-G", "A-T", "C-G", "C-T"), function(p)
      nums(rep_r[grep(paste0("^  ", p, ":"), rep_r)])[1], numeric(1))
    fr  <- nums(sub(".*:", "", rep_r[grep("^Site proportion and rates", rep_r)]))
    # Fix the fit's base frequencies too: +F (empirical) and +FO (ML) runs
    # both report them as pi(X) lines.
    pi  <- vapply(c("A", "C", "G", "T"), function(b)
      nums(rep_r[grep(sprintf("^  pi\\(%s\\) =", b), rep_r)])[1], numeric(1))
    model <- sprintf("GTR{%s}+F{%s}+R%d{%s}", paste(gtr, collapse = ","),
                     paste(pi, collapse = ","), k_best_of("R"),
                     paste(fr, collapse = ","))
    iqtree <- Sys.getenv("IQTREE_BIN",
                         "/home/rachel/software/iqtree-3.1.4-Linux-intel/bin/iqtree3")
    processx::run(iqtree, c("-s", aln, "-m", model,
                            "-te", paste0(fit_of("R"), ".treefile"), "-blfix",
                            "-wspr", "--prefix", prefix, "-T", "1", "--redo"))
    lnl <- function(p) nums(grep("Log-likelihood of the tree",
                                 readLines(paste0(p, ".iqtree")), value = TRUE))[1]
    message(sprintf("+R%d re-evaluation lnL %.4f (fit %.4f)", k_best_of("R"),
                    -lnl(prefix), -lnl(fit_of("R"))))
  }
  as.matrix(read.delim(paste0(prefix, ".siteprob"))[, -1])
}

# --- Per-site +T posteriors ---------------------------------------------------------
post <- as.matrix(read.delim(paste0(fit, ".siteprob"))[, -1])
SITES <- nrow(post)
stopifnot(ncol(post) == k_best)
colnames(post) <- paste0("T", seq_len(k_best))

# --- Windows and their tree classes -------------------------------------------
tree_set <- trimws(readLines(file.path(mast, "mast_tree_sets",
                                       paste0("trees_K", k_best, ".newick"))))
tree_set <- tree_set[nzchar(tree_set)]
win_tree <- sort(Sys.glob(file.path(mast, "window_trees", "window_*", "window_*.treefile")))
K_max  <- length(win_tree)
breaks <- round(seq(0, SITES, length.out = K_max + 1))
windows <- data.frame(
  window = seq_len(K_max),
  start  = breaks[-length(breaks)] + 1,
  end    = breaks[-1],
  class  = vapply(win_tree, function(f) {
    i <- match(trimws(paste(readLines(f), collapse = "")), tree_set)
    if (is.na(i)) NA_character_ else paste0("T", i)
  }, character(1), USE.NAMES = FALSE))
stopifnot(sum(!is.na(windows$class)) == k_best)
windows$weight <- weights[as.integer(sub("T", "", windows$class))]
write.csv(windows, file.path(out_dir, "mast_windows.csv"), row.names = FALSE)

# --- Smoothed class calls ---------------------------------------------------------
# Mean over a centred window of w sites: wrapped for a circular genome,
# truncated at the ends of a linear one.
smooth <- function(v, w) {
  h <- (w - 1) %/% 2
  if (cfg$circular) {
    padded <- c(tail(v, h), v, head(v, h))
    return(as.numeric(stats::filter(padded, rep(1 / w, w), sides = 2))[(h + 1):(h + length(v))])
  }
  cs <- c(0, cumsum(v))
  lo <- pmax(seq_along(v) - h, 1)
  hi <- pmin(seq_along(v) + h, length(v))
  (cs[hi + 1] - cs[lo]) / (hi - lo + 1)
}
map <- paste0("T", max.col(post, ties.method = "first"))
smoothed <- apply(post, 2, smooth, w = SMOOTH)
call <- paste0("T", max.col(smoothed, ties.method = "first"))

# Reference positions alongside each column (NA where the reference has none).
coords <- read.csv(cfg$coords)
site_table <- data.frame(aln_col = seq_len(SITES))
for (v in setdiff(names(coords), "aln_col"))
  site_table[[v]] <- coords[[v]][match(site_table$aln_col, coords$aln_col)]
site_table <- cbind(site_table, post, MAP = map, MAP_smoothed = call)
write.csv(site_table, file.path(out_dir, paste0("site_classes", sfx, ".csv")), row.names = FALSE)

# Runs of the same class, drawn as one rectangle each.
r <- rle(call)
runs <- data.frame(class = r$values, end = cumsum(r$lengths))
runs$start <- runs$end - r$lengths + 1

# --- Gene map -------------------------------------------------------------------
# One box per region, all one fill, so the dividers mark sub-region boundaries.
# Regions crossing the origin (start > end) are split, labelled on the longer
# piece.
feat <- read.csv(cfg$features)
feat$start <- feat$aln_start
feat$end   <- feat$aln_end
genes <- do.call(rbind, lapply(seq_len(nrow(feat)), function(i) {
  f <- feat[i, ]
  if (f$start <= f$end) return(cbind(f, show = TRUE))
  piece <- rbind(transform(f, end = SITES), transform(f, start = 1))
  len <- piece$end - piece$start
  cbind(piece, show = len == max(len))
}))
if (cfg$names == "outside") {
  # Gene names go outside; a gene without sub-regions has no inside label.
  genes$show <- genes$show & genes$gene %in% feat$gene[duplicated(feat$gene)]
  orfs <- do.call(rbind, lapply(split(feat, feat$gene), function(f)
    data.frame(label = f$gene[1], at = f$start[1])))
} else {
  orfs <- data.frame(label = character(0), at = numeric(0))
}

# --- Row geometry (y, top to bottom) ------------------------------------------------
lanes   <- if (is.null(cfg$lanes)) {
  setNames(rep(1, length(unique(feat$gene))), unique(feat$gene))
} else cfg$lanes
n_lanes <- max(lanes)
HALF    <- 0.25
WIN_Y   <- 5.95                                       # window row centre
LANE_Y  <- WIN_Y - 0.75 - (n_lanes - lanes) * 0.6     # gene lanes
# Room under the bottom lane for labels placed below their box.
CLASS_Y <- min(LANE_Y) - if (length(cfg$below)) 0.9 else 0.75
genes$y   <- LANE_Y[genes$gene]
genes$mid <- (genes$start + genes$end) / 2
genes$label_y <- ifelse(genes$label %in% cfg$below, genes$y - HALF - 0.2, genes$y)
orfs$y <- LANE_Y[orfs$label]
rows <- data.frame(y = c(WIN_Y, mean(range(LANE_Y)), CLASS_Y),
                   label = c("Alignment\nwindows", "Genes", "Inferred\nmodel class"))

# --- Colours ----------------------------------------------------------------------
# Viridis, to match the manuscript's other figures. Tree classes take evenly
# spaced viridis steps. +H and +R classes (mixtures figure) are ordered slow ->
# fast, so each ramps light -> dark up to its family colour from the
# empirical IC figure (empirical_ic_rank.R: +R #440154, +H #21918C).
# Unselected windows take a mid grey, darker than the near-white gene fill, so
# the two never read as one.
CLASS_COLOURS <- setNames(viridisLite::viridis(k_best),
                          paste0("T", seq_len(k_best)))
# Light tint -> the family colour, which is the darkest step (the +R purple is
# already near black, so ramping past it would merge the fast classes).
family_ramp <- function(colour, k)
  grDevices::colorRampPalette(c(grDevices::colorRampPalette(c("white", colour))(7)[2],
                                colour))(k)
UNSELECTED <- "#B3B3B3"
GENE_FILL  <- "#EDEDED"
windows$fill <- ifelse(is.na(windows$class), UNSELECTED, CLASS_COLOURS[windows$class])
# Window number in white or ink, whichever contrasts more with the fill.
contrast <- function(l1, l2) (pmax(l1, l2) + 0.05) / (pmin(l1, l2) + 0.05)
fill_lum <- rel_luminance(t(grDevices::col2rgb(windows$fill)) / 255)
ink_lum  <- rel_luminance(t(grDevices::col2rgb(INK[["primary"]])) / 255)
windows$ink <- ifelse(contrast(fill_lum, 1) >= contrast(fill_lum, ink_lum),
                      "#FFFFFF", INK[["primary"]])
windows$mid <- (windows$start + windows$end) / 2

GRID_X  <- cfg$grid
LW_BOX  <- pt_lw(0.5)
TXT     <- 7 / .pt      # 7 pt, the theme's tick-label size
TXT_SM  <- 6.5 / .pt    # sub-region labels
TXT_KEY <- 6 / .pt      # class key beside the mixture tracks
# Row labels sit left of the panel by a fixed share of its width.
row_x <- function(share) -share * SITES

# Map layers, shared by both figures. `track` places them in the top facet of
# the mixtures figure and is ignored by the single-panel map.
TRACKS <- c(G = "map",
            T = sprintf("+T\nK = %d", k_best),
            H = sprintf("+H\nK = %d", k_best_of("H")),
            R = sprintf("+R\nK = %d", k_best_of("R")))
track_f <- function(k) factor(TRACKS[[k]], levels = TRACKS)
windows$track <- genes$track <- runs$track <- rows$track <- track_f("G")
# Positions live in the data, not in aes() expressions on these constants, so
# the saved plot objects (plots.rds) draw without this script's environment.
windows$y <- WIN_Y
runs$y    <- CLASS_Y
genes$ymin <- genes$y - HALF; genes$ymax <- genes$y + HALF
windows$ymin <- windows$y - HALF; windows$ymax <- windows$y + HALF
runs$ymin <- runs$y - HALF; runs$ymax <- runs$y + HALF
orfs$x <- orfs$at - 0.008 * SITES
orfs$track <- if (nrow(orfs)) track_f("G") else factor(character(0), levels = TRACKS)

grid_layer <- geom_vline(xintercept = GRID_X, linetype = "22", colour = "#D0D0D0",
                         linewidth = LW_GRID)
map_layers <- list(
  geom_rect(data = windows,
            aes(xmin = start - 0.5, xmax = end + 0.5,
                ymin = ymin, ymax = ymax),
            fill = windows$fill, colour = "white", linewidth = LW_BOX),
  geom_text(data = windows, aes(mid, y, label = window),
            colour = windows$ink, size = TXT),
  geom_rect(data = genes,
            aes(xmin = start - 0.5, xmax = end + 0.5,
                ymin = ymin, ymax = ymax),
            fill = GENE_FILL, colour = INK[["secondary"]], linewidth = LW_BOX),
  geom_text(data = genes[genes$show, ], aes(mid, label_y, label = label),
            size = TXT_SM, colour = INK[["primary"]]),
  geom_text(data = orfs, aes(x, y, label = label),
            hjust = 1, size = TXT, fontface = "bold.italic",
            colour = INK[["primary"]]),
  geom_rect(data = runs,
            aes(xmin = start - 0.5, xmax = end + 0.5,
                ymin = ymin, ymax = ymax, fill = class)))
row_labels <- function(data, x)
  geom_text(data = data, aes(x, y, label = label), hjust = 1,
            size = TXT, lineheight = 0.9, colour = INK[["primary"]])
x_scale <- scale_x_continuous(breaks = GRID_X, labels = label_comma(), expand = c(0, 0))
x_ticks <- theme(axis.ticks.x = element_line(colour = INK[["secondary"]], linewidth = LW_GRID),
                 axis.ticks.length.x = unit(2.5, "pt"))

p <- ggplot() + grid_layer + map_layers + row_labels(rows, row_x(0.022)) +
  scale_fill_manual(values = CLASS_COLOURS, guide = "none") +
  x_scale +
  scale_y_continuous(breaks = NULL) +
  coord_cartesian(xlim = c(1, SITES), ylim = c(CLASS_Y - HALF, WIN_Y + HALF),
                  clip = "off") +
  fig_labs(x = "Alignment position (nt)", y = NULL,
           title = sprintf("%s: MAST windows and inferred tree classes", dataset)) +
  theme_kpower(grid = "none") + x_ticks +
  theme(plot.margin = margin(4, 8, 2, 52))

save_fig(p, file.path(fig_dir, paste0(dataset, "_gene_map_", tag, sfx, ".pdf")), width = "double",
         height = cfg$height[["map"]])

# --- Mixtures figure: the map above +T, +H and +R posterior tracks -------------
# Each track stacks that family's K_best class posteriors, averaged over the
# same SMOOTH-site window as the class row.
fam_post <- list(T = post,
                 H = as.matrix(read.delim(paste0(fit_of("H"), ".siteprob"))[, -1]),
                 R = r_siteprob())
stopifnot(all(vapply(fam_post, nrow, 0) == SITES))

fam_report <- function(f, pattern)
  nums(sub(".*:", "", grep(pattern, readLines(paste0(fit_of(f), ".iqtree")), value = TRUE)[1]))
w_H  <- fam_report("H", "^Heterotachy weights")
tl_H <- fam_report("H", "^Heterotachy tree lengths")
fr_R <- matrix(fam_report("R", "^Site proportion and rates"), nrow = 2)
class_labels <- list(
  T = sprintf("T%d  w %.2f", seq_along(weights), weights),
  H = sprintf("H%d  w %.2f, L %.1f", seq_along(w_H), w_H, tl_H),
  R = sprintf("R%d  w %.2f, r %.2f", seq_len(ncol(fr_R)), fr_R[1, ], fr_R[2, ]))

MIX_COLOURS <- c(
  CLASS_COLOURS,
  setNames(family_ramp("#21918C", length(w_H)), paste0("H", seq_along(w_H))),
  setNames(family_ramp("#440154", ncol(fr_R)),
           paste0("R", seq_len(ncol(fr_R)))))

area <- do.call(rbind, lapply(names(fam_post), function(f) {
  m <- fam_post[[f]]
  do.call(rbind, lapply(seq_len(ncol(m)), function(j)
    data.frame(track = track_f(f), pos = seq_len(SITES),
               class = paste0(f, j),
               p = smooth(m[, j], SMOOTH))))
}))
area$class <- factor(area$class, levels = names(MIX_COLOURS))

# Right-margin key, one column, top-down in stacking order. More than four
# rows do not fit a short track, so they spread a little into the gaps
# between tracks.
KEY_X <- SITES * 1.019
key <- do.call(rbind, lapply(names(class_labels), function(f) {
  k <- length(class_labels[[f]])
  ends <- if (k > 4) c(1.12, -0.12) else c(0.95, 0.05)
  data.frame(track = track_f(f), class = paste0(f, seq_len(k)),
             label = class_labels[[f]], y = seq(ends[1], ends[2], length.out = k))
}))
key$class <- factor(key$class, levels = names(MIX_COLOURS))
key$x       <- KEY_X
key$x_label <- KEY_X + 0.0156 * SITES
mix_rows <- do.call(rbind, lapply(c("T", "H", "R"), function(f)
  data.frame(track = track_f(f), y = 0.5, label = TRACKS[[f]])))

# Facet heights follow the y ranges (space = "free_y"); tracks span 0-1.
span <- rbind(data.frame(track = track_f("G"), y = c(CLASS_Y - HALF, WIN_Y + HALF)),
              do.call(rbind, lapply(c("T", "H", "R"), function(f)
                data.frame(track = rep(track_f(f), 2), y = c(0, 1)))))

p_mix <- ggplot() + grid_layer +
  geom_area(data = area, aes(pos, p, fill = class), colour = NA,
            outline.type = "full") +
  map_layers +
  geom_blank(data = span, aes(1, y)) +
  row_labels(rows, row_x(0.059)) + row_labels(mix_rows, row_x(0.059)) +
  geom_point(data = key, aes(x, y, colour = class), shape = 15, size = 1.8) +
  geom_text(data = key, aes(x_label, y, label = label), hjust = 0,
            size = TXT_KEY, colour = INK[["secondary"]]) +
  facet_grid(track ~ ., scales = "free_y", space = "free_y") +
  scale_fill_manual(values = MIX_COLOURS, guide = "none") +
  scale_colour_manual(values = MIX_COLOURS, guide = "none") +
  x_scale +
  scale_y_continuous(breaks = function(l) if (l[2] > 2) numeric(0) else c(0, 1),
                     expand = c(0, 0)) +
  coord_cartesian(xlim = c(1, SITES), clip = "off") +
  fig_labs(x = "Alignment position (nt)", y = NULL,
           title = sprintf("%s: MAST windows and mixture-class posteriors", dataset)) +
  theme_kpower(grid = "none") + x_ticks +
  theme(strip.text    = element_blank(),
        panel.spacing = unit(11, "pt"),
        plot.margin   = margin(4, 78, 2, 52))

save_fig(p_mix, file.path(fig_dir, paste0(dataset, "_gene_map_", tag, sfx, "_mixtures.pdf")),
         width = "double", height = cfg$height[["mixtures"]])

# Plot objects for gene_map_combined.R.
saveRDS(list(map = p, mixtures = p_mix, height = cfg$height),
        file.path(out_dir, paste0("plots", sfx, ".rds")))
