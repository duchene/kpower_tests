# kpower simulation tests -- Step 13: power and RF heatmaps side by side
#
# Left : correct family & K recovery under BIC (as power_heatmap_BIC, 03)
# Right: mean RF distance to the true tree (as rf_heatmap, 11): K = 1 ML tree
#        for +R/+H; top-weighted MAST tree vs nearest class tree for +T
#
# Power keeps the shared purple ramp (SEQ_COLOURS, as in 03). RF takes a
# different single-hue ramp (ColorBrewer Reds) so the two panels are not read
# as the same quantity; dark = more in both (more recovery / more tree error).
#
# Input : results/correct_by_ic.csv (03), results/rf_dist.csv (11)
# Output: results/power_rf_heatmaps.{pdf,svg,png}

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

for (f in c("correct_by_ic.csv", "rf_dist.csv"))
  if (!file.exists(file.path(OUT_BASE, f)))
    stop("Missing results/", f, " -- run 03_plot_power.R and 11_rf_heatmap.R first.")

ROW_LEVELS <- c("+R sep", "+R close", "+H sep", "+H close", "+T sep", "+T close")
RF_COLOURS <- grDevices::colorRampPalette(
  c("#FEE0D2", "#FCBBA1", "#FC9272", "#FB6A4A",
    "#EF3B2C", "#CB181D", "#A50F15", "#67000D"))(256)

add_rows <- function(d) {
  d$row_label <- factor(paste0(d$true_type, " ", d$tag), levels = ROW_LEVELS)
  d
}

# --- Power: BIC correct family & K, mean over reps --------------------------
cbi <- read.csv(file.path(OUT_BASE, "correct_by_ic.csv"), stringsAsFactors = FALSE)
pw  <- aggregate(success ~ true_type + true_K + tag + seq_length,
                 data = cbi[cbi$ic == "BIC", ], FUN = mean)
pw  <- add_rows(pw)
pw$ink <- label_ink_for_fill(pw$success, colours = SEQ_COLOURS, limits = c(0, 1))

# --- RF: mean per scenario ---------------------------------------------------
rf <- read.csv(file.path(OUT_BASE, "rf_dist.csv"), stringsAsFactors = FALSE)
rf <- aggregate(rf ~ true_type + true_K + tag + seq_length, data = rf, FUN = mean)
rf <- add_rows(rf)
rf_lim <- c(0, max(rf$rf))
rf$ink <- label_ink_for_fill(rf$rf, colours = RF_COLOURS, limits = rf_lim)

heat <- function(d, value, fmt, colours, limits, legend, labels = waiver(),
                 show_y = TRUE) {
  ggplot(d, aes(factor(seq_length), row_label, fill = .data[[value]])) +
    geom_tile(colour = "white", linewidth = 0.6) +
    geom_text(aes(label = sprintf(fmt, .data[[value]]), colour = I(ink)),
              size = 2.4) +
    facet_wrap(~ paste("K =", true_K), ncol = 1) +
    scale_fill_gradientn(colours = colours, limits = limits, labels = labels,
                         name = legend) +
    scale_y_discrete(limits = rev) +
    guides(fill = guide_colourbar(title.position = "top", barwidth = 0.4,
                                  barheight = 8, ticks.colour = NA)) +
    labs(x = "Sequence length (sites)", y = NULL) +
    theme_kpower(grid = "none") +
    theme(axis.ticks = element_blank(),
          axis.text.y = if (show_y) element_text() else element_blank(),
          legend.position  = "right",
          legend.direction = "vertical",
          legend.key.width = unit(8, "pt"))
}

p_pw <- heat(pw, "success", "%.1f",
             SEQ_COLOURS, c(0, 1), "Correct family\n& K (BIC)")
p_rf <- heat(rf, "rf", "%.1f", RF_COLOURS, rf_lim, "Mean RF\ndistance",
             show_y = FALSE)

# Two panels in one figure via grid viewports (patchwork is not installed).
# Left panel is wider because it carries the shared row labels.
draw <- function() {
  grid.newpage()
  pushViewport(viewport(layout = grid.layout(1, 2, widths = unit(c(1.12, 1), "null"))))
  print(p_pw, vp = viewport(layout.pos.row = 1, layout.pos.col = 1))
  print(p_rf, vp = viewport(layout.pos.row = 1, layout.pos.col = 2))
  grid.text("A", x = unit(4, "pt"), y = unit(1, "npc") - unit(6, "pt"),
            just = c("left", "top"), gp = gpar(fontface = "bold", fontsize = 10, fontfamily = FIG_FONT))
  grid.text("B", x = unit(0.528, "npc"), y = unit(1, "npc") - unit(6, "pt"),
            just = c("left", "top"), gp = gpar(fontface = "bold", fontsize = 10, fontfamily = FIG_FONT))
}

W <- FIG_WIDTH[["double"]]; H <- 6.0
out <- file.path(OUT_BASE, "power_rf_heatmaps")
fig_cairo_pdf(paste0(out, ".pdf"), width = W, height = H); draw(); invisible(dev.off())
fig_svg(paste0(out, ".svg"), width = W, height = H, bg = "white"); draw(); invisible(dev.off())
grDevices::png(paste0(out, ".png"), width = W, height = H, units = "in",
               res = FIG_PNG_DPI, bg = "white", type = "cairo"); draw(); invisible(dev.off())
message("  power_rf_heatmaps.{pdf,svg,png}", sprintf("  (%.2f x %.2f in)", W, H))
