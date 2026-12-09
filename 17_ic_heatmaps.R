# kpower simulation tests -- Step 17: recovery heatmaps for BIC, AIC and AICc
#
# Same layout as 15 (abc_heatmaps), but all three columns show one quantity --
# the proportion of reps where the criterion selected the simulation model
# (correct family AND K, as power_heatmap_<IC> in 03) -- under a different
# information criterion each:
#   a) BIC   b) AIC   c) AICc
# K = 2 on the top row, K = 3 underneath.
#
# The columns share one colour scale (the purple ramp of panel b in 15), so a
# single legend sits under the middle column and tiles compare directly across
# criteria. Panels are joined with gtable::cbind/rbind so the tile areas are
# identical in size; only the first column carries the row labels.
#
# Input : results/correct_by_ic.csv (03)
# Output: results/ic_heatmaps.{pdf,svg,png}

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

if (!file.exists(file.path(OUT_BASE, "correct_by_ic.csv")))
  stop("Missing results/correct_by_ic.csv -- run 03_plot_power.R first.")

ICS        <- c("BIC", "AIC", "AICc")      # column order, left to right
ROW_LEVELS <- c("+R sep", "+R close", "+H sep", "+H close", "+T sep", "+T close")
ramp <- function(...) grDevices::colorRampPalette(c(...), space = "Lab")(256)
ACC_COLOURS <- ramp("#F3EEF7", "#9C7BB8", "#440154")
FMT         <- "%.1f"                      # tile labels, as panel b in 15
# Space under the tiles, as in 15.
GAP_PT          <- 5
AXIS_TITLE_TOP  <- GAP_PT - 1.0   # margin above "Sequence length (sites)"
LEGEND_TOP      <- GAP_PT + 1.2   # margin above the legend title
TAG_ROOM        <- 16             # top margin holding the "a)  BIC" tags

cbi <- read.csv(file.path(OUT_BASE, "correct_by_ic.csv"), stringsAsFactors = FALSE)
missing_ic <- setdiff(ICS, unique(cbi$ic))
if (length(missing_ic))
  stop("correct_by_ic.csv has no ", paste(missing_ic, collapse = "/"),
       " calls -- rebuild it with REBUILD_CORRECT_BY_IC=1 03_plot_power.R.")
cbi$value <- as.numeric(cbi$correct_family & cbi$correct_K)
acc <- aggregate(cbi["value"],
                 cbi[c("ic", "true_type", "true_K", "tag", "seq_length")],
                 FUN = mean)
acc$row_label <- factor(paste0(acc$true_type, " ", acc$tag), levels = ROW_LEVELS)
acc$ink <- label_ink_for_fill(acc$value, colours = ACC_COLOURS)

# One heatmap per IC x K. The column tag ("a)  BIC") is drawn on the top row
# only; the bottom row keeps an invisible tag so both rows have the same
# layout. Only the bottom row carries the x-axis, and only its middle column
# the legend.
heat <- function(ic, K, tag, show_y = TRUE, bottom = TRUE, legend = FALSE) {
  d <- acc[acc$ic == ic & acc$true_K == K, ]
  ggplot(d, aes(factor(seq_length), row_label, fill = value)) +
    geom_tile(colour = "white", linewidth = 0.6) +
    geom_text(aes(label = sprintf(FMT, value), colour = I(ink)), size = 2.2) +
    facet_wrap(~ paste("K =", true_K), ncol = 1) +
    scale_fill_gradientn(colours = ACC_COLOURS, limits = c(0, 1),
                         name = "Proportion of replicates with\ncorrect family & K",
                         oob = scales::squish) +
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
          legend.position  = if (legend) "bottom" else "none",
          legend.direction = "horizontal",
          legend.title     = element_text(hjust = 0.5),   # centred over the bar
          legend.box.spacing = unit(0, "pt"),
          legend.margin    = margin(t = LEGEND_TOP),
          # The tag is longer than the bare letter of 15, and a tag in the
          # margin reserves a column as wide as itself, which would shrink the
          # tiles. Anchor it to the plot's top-left corner instead, sitting
          # just above it in a strip of top margin left free for it.
          plot.tag.location = "plot",
          plot.tag.position = c(0, 1),
          plot.margin = margin(t = TAG_ROOM, r = 5.5, b = 5.5, l = 5.5),
          plot.tag = element_text(face = "bold", size = 10, hjust = 0, vjust = 0,
                                  colour = if (bottom) NA else NULL))
}

tags <- sprintf("%s)  %s", letters[seq_along(ICS)], ICS)
mid  <- ceiling(length(ICS) / 2)
row <- function(K, bottom) {
  ps <- lapply(seq_along(ICS), function(i)
    heat(ICS[i], K, tags[i], show_y = i == 1, bottom = bottom,
         legend = bottom && i == mid))
  # gtable::cbind keeps each plot's fixed-width columns (row labels, margins)
  # and splits the remaining width equally among the 1null panel columns, so
  # the tiles are the same size in every panel.
  do.call(gtable:::cbind.gtable, c(lapply(ps, ggplotGrob), size = "max"))
}
g <- gtable:::rbind.gtable(row(2, bottom = FALSE), row(3, bottom = TRUE),
                           size = "max")
draw <- function() { grid.newpage(); grid.draw(g) }

W <- FIG_WIDTH[["double"]]; H <- 6.0
out <- file.path(OUT_BASE, "ic_heatmaps")
grDevices::cairo_pdf(paste0(out, ".pdf"), width = W, height = H); draw(); invisible(dev.off())
grDevices::svg(paste0(out, ".svg"), width = W, height = H, bg = "white"); draw(); invisible(dev.off())
grDevices::png(paste0(out, ".png"), width = W, height = H, units = "in",
               res = FIG_PNG_DPI, bg = "white", type = "cairo"); draw(); invisible(dev.off())
message("  ic_heatmaps.{pdf,svg,png}", sprintf("  (%.2f x %.2f in)", W, H))
