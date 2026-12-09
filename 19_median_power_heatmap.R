# kpower simulation tests -- Step 19: median kpower power, on its own
#
# Panel c of abc_heatmaps_median (15) as a standalone figure: per scenario, the
# median over reps of kpower's power for the BIC-selected model
# (power_all$BIC$power within the chosen family, from 14). K = 2 on top,
# K = 3 underneath, laid out as max_power_heatmap (14).
#
# Colours are those of the power panel in 15: the teal ramp over 0-1, curved
# (colour position = power^PWR_POW) because power values are all high, so the
# ramp darkens faster towards 1 and keeps the high values apart.
#
# Input : results/max_power.csv (14)
# Output: results/median_power_heatmap.{pdf,svg,png}
#
#   Rscript 19_median_power_heatmap.R [median|mean]     (default: median;
#   "mean" writes mean_power_heatmap.* instead)

suppressPackageStartupMessages(library(ggplot2))

SCRIPT_DIR <- tryCatch(
  dirname(normalizePath(sys.frame(1)$ofile, mustWork = FALSE)),
  error = function(e) getwd()
)
OUT_BASE <- local({
  o <- Sys.getenv("KPOWER_RESULTS_DIR", "results")
  if (startsWith(o, "/")) o else file.path(SCRIPT_DIR, o)
})

source(file.path(SCRIPT_DIR, "00_plot_theme.R"))

STAT <- local({ a <- commandArgs(TRUE); if (length(a)) a[1] else "median" })
stopifnot(STAT %in% c("median", "mean"))

if (!file.exists(file.path(OUT_BASE, "max_power.csv")))
  stop("Missing results/max_power.csv -- run 14_max_power_heatmap.R first.")

ROW_LEVELS <- c("+R sep", "+R close", "+H sep", "+H close", "+T sep", "+T close")
# Power ramp and its curvature, as in 15.
ramp <- function(...) grDevices::colorRampPalette(c(...), space = "Lab")(256)
PWR_COLOURS <- ramp("#E8F5F4", "#8FD0C9", "#21918C", "#0B4643")
PWR_LIM     <- c(0, 1)
PWR_POW     <- 2          # 1 = even ramp; larger = more contrast near 1
PWR_VALUES  <- seq(0, 1, length.out = length(PWR_COLOURS))^(1 / PWR_POW)

mp <- read.csv(file.path(OUT_BASE, "max_power.csv"), stringsAsFactors = FALSE)
hd <- aggregate(mp["power"], mp[c("true_type", "true_K", "tag", "seq_length")],
                FUN = match.fun(STAT))
hd$row_label <- factor(paste0(hd$true_type, " ", hd$tag), levels = ROW_LEVELS)
hd$ink <- label_ink_for_fill(hd$power^PWR_POW,   # ramp position, as the fill
                             colours = PWR_COLOURS, limits = PWR_LIM)

p <- ggplot(hd, aes(factor(seq_length), row_label, fill = power)) +
  geom_tile(colour = "white", linewidth = 0.6) +
  geom_text(aes(label = sprintf("%.2f", power), colour = I(ink)), size = 2.4) +
  facet_wrap(~ paste("K =", true_K), ncol = 1) +
  scale_fill_gradientn(colours = PWR_COLOURS, values = PWR_VALUES,
                       limits = PWR_LIM, oob = scales::squish,
                       name = paste0(tools::toTitleCase(STAT), "\nkpower\npower")) +
  scale_y_discrete(limits = rev) +
  guides(fill = guide_colourbar(title.position = "top", barwidth = 0.4,
                                barheight = 8, ticks.colour = NA)) +
  labs(x = "Sequence length (sites)", y = NULL) +
  theme_kpower(grid = "none") +
  theme(axis.ticks = element_blank(),
        legend.position  = "right",
        legend.direction = "vertical",
        legend.key.width = unit(8, "pt"))

save_fig(p, file.path(OUT_BASE, paste0(STAT, "_power_heatmap.pdf")),
         width = "onehalf", height = 6.0)
