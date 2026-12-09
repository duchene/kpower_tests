# kpower simulation tests -- Step 15: three-panel heatmap figure
#
# A: mean normalised RF distance to the true tree (/ RF_MAX). +R/+H: the tree
#    from the within-family BIC-selected fit (rf_sel from 11), NOT the K = 1
#    tree; reps without per-K treefiles (L = 9000 reps 1-10) are left out of
#    the mean. +T: top-weighted MAST tree vs nearest class tree (rf from 11).
# B: proportion of reps where BIC selected the simulation model -- correct
#    family AND K (as power_heatmap_BIC, 03)
# C: mean (or median) kpower power for the BIC-selected model over the same reps
#    (power_all$BIC$power within the chosen family, from 14). The legend runs
#    0-1 like B, but power values are all high (0.75-1), so the ramp is curved
#    (colour position = power^PWR_POW): one continuous gradient that darkens
#    faster towards 1, which keeps the high values apart.
#
# Each panel takes its own single-hue light-to-dark ramp built on the viridis
# family colours (purple #440154, teal #21918C, yellow #FDE725); dark = more in
# all three. The yellow ramp runs on to amber so high values stay visible.
# Panels are joined with gtable::cbind/rbind so
# the tile areas are identical in size; only the first column carries the row
# labels. Panels are lettered per column (a-c, on the K = 2 top row); the
# K = 3 row underneath belongs to the same letters.
#
# Input : results/rf_dist.csv (11), results/correct_by_ic.csv (03),
#         results/max_power.csv (14)
# Output: results/abc_heatmaps.{pdf,svg,png} (mean power in c)
#         results/abc_heatmaps_median.{pdf,svg,png} (median power in c)

suppressPackageStartupMessages({library(ggplot2); library(grid)})

SCRIPT_DIR <- tryCatch(
  dirname(normalizePath(sys.frame(1)$ofile, mustWork = FALSE)),
  error = function(e) getwd()
)
OUT_BASE <- local({
  o <- Sys.getenv("KPOWER_RESULTS_DIR", "results")
  if (startsWith(o, "/")) o else file.path(SCRIPT_DIR, o)
})

source(file.path(SCRIPT_DIR, "00_plot_theme.R"))

for (f in c("rf_dist.csv", "correct_by_ic.csv", "max_power.csv"))
  if (!file.exists(file.path(OUT_BASE, f)))
    stop("Missing results/", f,
         " -- run 03_plot_power.R, 11_rf_heatmap.R and 14_max_power_heatmap.R first.")

N_TIPS     <- 20                       # alignments/test_tree.nwk
RF_MAX     <- 2 * (N_TIPS - 3)
ROW_LEVELS <- c("+R sep", "+R close", "+H sep", "+H close", "+T sep", "+T close")
ramp <- function(...) grDevices::colorRampPalette(c(...), space = "Lab")(256)
ACC_COLOURS <- ramp("#F3EEF7", "#9C7BB8", "#440154")
PWR_COLOURS <- ramp("#E8F5F4", "#8FD0C9", "#21918C", "#0B4643")
PWR_LIM     <- c(0, 1)
PWR_POW     <- 2          # 1 = even ramp; larger = more contrast near 1
# Where each ramp colour sits on the 0-1 power scale.
PWR_VALUES  <- seq(0, 1, length.out = length(PWR_COLOURS))^(1 / PWR_POW)
# Space under the tiles, in points of visible gap (ink to ink): tick labels ->
# axis title -> legend title are all GAP_PT apart. The margins below are what
# gives that once each text's own line box (ascender/descender room) is counted;
# check with a ruler on the PNG if the fonts or sizes change.
GAP_PT          <- 5
AXIS_TITLE_TOP  <- GAP_PT - 1.0   # margin above "Sequence length (sites)"
LEGEND_TOP      <- GAP_PT + 1.2   # margin above the legend title
RF_COLOURS  <- ramp("#FFFCE8", "#FDE725", "#F5B700", "#D9780B")

scenario_mean <- function(d, value) {
  d <- aggregate(d[value], d[c("true_type", "true_K", "tag", "seq_length")],
                 FUN = mean)
  d$row_label <- factor(paste0(d$true_type, " ", d$tag), levels = ROW_LEVELS)
  d
}

# --- Normalised RF --------------------------------------------------------
rf <- read.csv(file.path(OUT_BASE, "rf_dist.csv"), stringsAsFactors = FALSE)
if (!"rf_sel" %in% names(rf))
  stop("rf_dist.csv has no rf_sel column -- rerun 11_rf_heatmap.R.")
# +R/+H: selected-fit tree; +T: top-weighted MAST tree.
rf$value <- ifelse(rf$true_type == "+T", rf$rf, rf$rf_sel) / RF_MAX
rf <- scenario_mean(rf[!is.na(rf$value), ], "value")
rf_lim <- c(0, max(rf$value))
rf$ink <- label_ink_for_fill(rf$value, colours = RF_COLOURS, limits = rf_lim)

# --- Correct family & K ---------------------------------------------------
cbi <- read.csv(file.path(OUT_BASE, "correct_by_ic.csv"), stringsAsFactors = FALSE)
cbi <- cbi[cbi$ic == "BIC", ]
cbi$value <- as.numeric(cbi$correct_family & cbi$correct_K)
acc <- scenario_mean(cbi, "value")
acc$ink <- label_ink_for_fill(acc$value, colours = ACC_COLOURS)

# --- kpower power (per-rep, summarised per scenario below) ------------------
mp_raw <- read.csv(file.path(OUT_BASE, "max_power.csv"), stringsAsFactors = FALSE)
mp_raw$value <- mp_raw$power

# One heatmap per K: K = 2 on top, K = 3 underneath. The column letter (a-c)
# is drawn on the top row only; the bottom row keeps an invisible tag so both
# rows have the same layout. Only the bottom row carries x-axis and legend.
heat <- function(d, K, fmt, colours, limits, legend, tag,
                 show_y = TRUE, bottom = TRUE, values = NULL) {
  d <- d[d$true_K == K, ]
  ggplot(d, aes(factor(seq_length), row_label, fill = value)) +
    geom_tile(colour = "white", linewidth = 0.6) +
    geom_text(aes(label = sprintf(fmt, value), colour = I(ink)), size = 2.2) +
    facet_wrap(~ paste("K =", true_K), ncol = 1) +
    scale_fill_gradientn(colours = colours, values = values, limits = limits,
                         name = legend, oob = scales::squish) +
    scale_y_discrete(limits = rev) +
    guides(fill = guide_colourbar(title.position = "top", barwidth = 6,
                                  barheight = 0.4, ticks.colour = NA)) +
    labs(x = "Sequence length (sites)", y = NULL, tag = tag) +
    theme_kpower(grid = "none") +
    theme(axis.ticks = element_blank(),
          axis.text.y = if (show_y) element_text() else element_blank(),
          axis.text.x  = if (bottom) element_text() else element_blank(),
          axis.title.x = if (bottom)
            element_text(margin = margin(t = AXIS_TITLE_TOP)) else element_blank(),
          legend.position  = if (bottom) "bottom" else "none",
          legend.direction = "horizontal",
          legend.title     = element_text(hjust = 0.5),   # centred over the bar
          legend.box.spacing = unit(0, "pt"),
          legend.margin    = margin(t = LEGEND_TOP),
          plot.tag = element_text(face = "bold", size = 10,
                                  colour = if (bottom) NA else NULL))
}

make_fig <- function(stat = c("mean", "median")) {
  stat <- match.arg(stat)
  mp <- aggregate(mp_raw["value"],
                  mp_raw[c("true_type", "true_K", "tag", "seq_length")],
                  FUN = match.fun(stat))
  mp$row_label <- factor(paste0(mp$true_type, " ", mp$tag), levels = ROW_LEVELS)
  mp$ink <- label_ink_for_fill(mp$value^PWR_POW,   # ramp position, as the fill
                               colours = PWR_COLOURS, limits = PWR_LIM)
  # Legend titles are all two lines so the three legends line up.
  pwr_title <- paste0(tools::toTitleCase(stat), " kpower\npower")

  row <- function(K, tags, bottom) {
    ps <- list(
      heat(rf,  K, "%.2f", RF_COLOURS,  rf_lim,
           "Mean normalised\nRF distance", tags[1],
           bottom = bottom),
      heat(acc, K, "%.2f", ACC_COLOURS, c(0, 1),
           "Proportion of replicates with\ncorrect family & K", tags[2],
           show_y = FALSE, bottom = bottom),
      heat(mp,  K, "%.2f", PWR_COLOURS, PWR_LIM, pwr_title, tags[3],
           show_y = FALSE, bottom = bottom, values = PWR_VALUES))
    # gtable::cbind keeps each plot's fixed-width columns (row labels,
    # margins) and splits the remaining width equally among the three 1null
    # panel columns, so the tiles are the same size in every panel.
    do.call(gtable:::cbind.gtable, c(lapply(ps, ggplotGrob), size = "max"))
  }
  g <- gtable:::rbind.gtable(row(2, c("a)", "b)", "c)"), bottom = FALSE),
                             row(3, c("a)", "b)", "c)"), bottom = TRUE),
                             size = "max")
  draw <- function() { grid.newpage(); grid.draw(g) }

  W <- FIG_WIDTH[["double"]]; H <- 6.0
  name <- if (stat == "mean") "abc_heatmaps" else "abc_heatmaps_median"
  out <- file.path(OUT_BASE, name)
  grDevices::cairo_pdf(paste0(out, ".pdf"), width = W, height = H); draw(); invisible(dev.off())
  grDevices::svg(paste0(out, ".svg"), width = W, height = H, bg = "white"); draw(); invisible(dev.off())
  grDevices::png(paste0(out, ".png"), width = W, height = H, units = "in",
                 res = FIG_PNG_DPI, bg = "white", type = "cairo"); draw(); invisible(dev.off())
  message("  ", name, ".{pdf,svg,png}", sprintf("  (%.2f x %.2f in)", W, H))
}

make_fig("mean")
make_fig("median")
