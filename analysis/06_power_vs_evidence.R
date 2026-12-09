# Step 6: reported power against BIC support for the selected K
#
# One point per simulated alignment (scenario x length x rep), from
# data/simulation/power_vs_evidence.csv (03). Within kpower's chosen family
# (the cross-family BIC winner on the alignment):
#   power          kpower's reported power for that family's K_best under BIC
#   dBIC           BIC(K_best - 1) - BIC(K_best): how strongly the data support
#                  the last class added. When K_best = 1 there is no smaller
#                  model, so dBIC = BIC(2) - BIC(1) instead (support for NOT
#                  adding a class); those points are drawn as crosses.
#   dBIC_runnerup  BIC(second-best K) - BIC(K_best). K_best = 1 needs no
#                  special case here, so every point is a dot.
# dBIC approximates 2 ln Bayes factor (Raftery 1995, doi:10.2307/271063); the
# dashed line at 10 is Kass & Raftery's (1995,
# doi:10.1080/01621459.1995.10476572) "very strong" threshold.
# The runner-up K is usually K_best + 1 (6,091 of 7,200 simulations), which
# barely improves lnL, so dBIC_runnerup is then mostly BIC's parameter penalty:
# ~38 ln(n) per extra +H/+T class (a new branch-length set / tree) but only
# 2 ln(n) per +R class.
#
# Figures (figures/, each as .pdf, .svg and .png):
#   power_vs_evidence_highlight_inferred_family
#     x = dBIC. One panel per inferred family (kpower's chosen family, the one
#     power is reported for), that family in colour over every other simulation
#     in grey, with the median power per x-axis bin overlaid.
#   power_vs_evidence_runnerup_by_Kbest_split_trueK
#     x = dBIC_runnerup, coloured by inferred K_best, one panel per simulated K.
#   power_vs_evidence_runnerup_by_Kbest_split_trueK_family
#     the same with a column per true family.
# KPOWER_PLOTS=<regex> writes only the figures whose name matches.
#
# Power is bunched near 1, so the y-axis is arcsine-square-root scaled (spreads
# out 0.9-1 and, unlike logit, keeps exact 0 and 1 finite). Labels stay on the
# proportion scale.

suppressPackageStartupMessages(library(ggplot2))

source(file.path(local({
  f <- sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE))
  if (length(f)) dirname(normalizePath(f)) else getwd()
}), "00_paths.R"))
source(file.path(ANALYSIS_DIR, "00_plot_theme.R"))

EV_CSV <- file.path(SIM_DATA, "power_vs_evidence.csv")
if (!file.exists(EV_CSV))
  stop("Missing data/simulation/power_vs_evidence.csv -- run 03_reported_power.R first.")
d <- read.csv(EV_CSV, stringsAsFactors = FALSE)

# Family colours match the empirical delta-IC figures (07).
FAMILY_COLOURS <- c("+R" = "#440154", "+H" = "#21918C", "+T" = "#D4AC0D")
d$true_type   <- factor(d$true_type,   levels = names(FAMILY_COLOURS))
d$chosen_type <- factor(d$chosen_type, levels = names(FAMILY_COLOURS))

# K colours (Okabe-Ito), shared by inferred and simulated K so K = 2 / 3 read
# the same in both versions; K = 1 is grey (no mixture).
K_COLOURS <- c("1" = "#999999", "2" = "#0072B2", "3" = "#E69F00",
               "4" = "#009E73", "5" = "#CC79A7")

asinsqrt <- scales::trans_new("asinsqrt",
  transform = function(p) asin(sqrt(p)),
  inverse   = function(x) sin(x)^2)

# One reference line, at Kass & Raftery's "very strong" cut-off (10). Their
# "strong" cut-off (6) sits almost on top of it on this axis and marks no
# change in power, so it is not drawn. Labelled by value only: BIC's
# Bayes-factor approximation is rough for nested mixtures, so the category
# name belongs in the caption, not on the plot.
THRESHOLD <- 10

# Median power along the x-axis, per colour group: the cloud is thousands of
# overlapping points with more than half at power = 1, so the trend is drawn
# explicitly. One bin between each pair of x-axis ticks, plotted at the bin's
# median dBIC; a bin needs MIN_BIN simulations to get a median and a group
# MIN_GROUP to get a line (K_best = 4 / 5 are a few dozen simulations and
# stay as points only).
X_BINS    <- c(0, 1, 3, 10, 30, 100, 300, 1000, 3000, 10000, Inf)
SHOW_TREND <- Sys.getenv("KPOWER_TREND", "1") == "1"   # KPOWER_TREND=0: points only
MIN_BIN   <- 15
MIN_GROUP <- 100
median_trend <- function(df, x, group) {
  df$bin <- cut(df[[x]], X_BINS, include.lowest = TRUE)
  out <- lapply(split(df, list(df[[group]], df$bin), drop = TRUE), function(g) {
    if (nrow(g) < MIN_BIN || sum(df[[group]] == g[[group]][1]) < MIN_GROUP)
      return(NULL)
    data.frame(group = g[[group]][1], x = median(g[[x]]),
               power = median(g$power))
  })
  out <- do.call(rbind, out)
  if (is.null(out)) return(NULL)
  out[order(out$group, out$x), ]
}

# dBIC spans ~0 to 10^4; a pseudo-log axis keeps the conventional threshold
# readable while still placing the large values. No vertical jitter: it would
# push power past 1, where asin(sqrt()) is undefined. With thousands of
# simulations the points are small, translucent and drawn in random order, so
# density shows as depth of colour and no group is hidden by drawing order.
# Crosses mark K_best = 1 on the K_best - 1 axis only, where its dBIC is
# K = 2 vs K = 1 instead.
SHAPES <- c("K_best vs K_best - 1" = 16, "K_best = 1 vs K = 2" = 4)
X_BREAKS <- c(0, 1, 3, 10, 30, 100, 300, 1000, 3000, 10000)
set.seed(1)
dp <- d[sample(nrow(d)), ]
evidence_plot <- function(colour_var, values, name, merge_shape = FALSE,
                          x = "dBIC",
                          xlab = expression(Delta * "BIC supporting inferred " * K[best]),
                          mark_K1 = TRUE, trend = SHOW_TREND,
                          label_inside = FALSE, highlight = NULL) {
  # mark_K1 = FALSE: K_best = 1 is drawn as a dot like every other point. Used
  # for the second-best-K axis, where K_best = 1 is not a different comparison.
  # label_inside = TRUE: the threshold label sits at the foot of the line
  # instead of above the panel, where a facet strip would be in its way.
  # highlight = <column>: for figures the caller facets by that column. Every
  # simulation is also drawn in grey beneath the coloured points; that layer
  # has no such column, so it repeats in each of its panels.
  shapes <- if (mark_K1) SHAPES else setNames(c(16, 16), names(SHAPES))
  lv <- levels(droplevels(factor(dp[[colour_var]])))
  tr <- if (trend) median_trend(dp, x, colour_var)
  if (is.null(tr)) trend <- FALSE else tr[[colour_var]] <- tr$group
  bg <- dp[setdiff(names(dp), highlight)]
  p <- ggplot(dp, aes(.data[[x]], power, colour = .data[[colour_var]])) +
    geom_vline(xintercept = THRESHOLD, linetype = "22",
               linewidth = pt_lw(0.75), colour = INK[["muted"]]) +
    (if (label_inside)
       annotate("text", x = THRESHOLD, y = 0.004,
                label = sprintf("Delta*BIC == %d", THRESHOLD), parse = TRUE,
                hjust = -0.12, size = 2.4, colour = INK[["muted"]])
     else
       annotate("text", x = THRESHOLD, y = 1,
                label = sprintf("Delta*BIC == %d", THRESHOLD), parse = TRUE,
                vjust = -1.1, size = 2.4, colour = INK[["muted"]])) +
    (if (!is.null(highlight))
       geom_point(data = bg, aes(.data[[x]], power, shape = comparison),
                  inherit.aes = FALSE, colour = "grey78", size = 1.0,
                  stroke = 0.3, alpha = 0.35)) +
    geom_point(aes(shape = comparison), size = 1.0, stroke = 0.3, alpha = 0.45) +
    # Median trend: white underlay so the line reads over the cloud.
    (if (trend) list(
      geom_line(data = tr, aes(x, power, group = group), inherit.aes = FALSE,
                colour = "white", linewidth = pt_lw(2.2), lineend = "round"),
      geom_line(data = tr, aes(x, power, colour = group, group = group),
                inherit.aes = FALSE, linewidth = pt_lw(1.0), lineend = "round",
                show.legend = FALSE),
      geom_point(data = tr, aes(x, power, fill = group), inherit.aes = FALSE,
                 shape = 21, colour = "white", size = 1.5, stroke = 0.4,
                 show.legend = FALSE),
      scale_fill_manual(values = values, guide = "none"))) +
    scale_colour_manual(values = values, name = name, breaks = lv) +
    scale_x_continuous(trans = scales::pseudo_log_trans(base = 10),
                       breaks = X_BREAKS,
                       labels = scales::label_comma(),
                       expand = expansion(mult = c(0.01, 0.02))) +
    scale_y_continuous(trans = asinsqrt, limits = c(0, 1),
                       breaks = c(0, 0.25, 0.5, 0.75, 0.9, 0.99, 1),
                       labels = c("0", "0.25", "0.50", "0.75", "0.90", "0.99", "1"),
                       expand = expansion(mult = c(0.01, 0.02))) +
    coord_cartesian(clip = "off") +       # threshold label sits above the panel
    fig_labs(x = xlab,
             y = "Power (BIC)",
             title = "Reported power vs BIC support for K_best") +
    theme_kpower(grid = "y") +
    # Legend in one row above the panel: with thousands of points there is no
    # empty corner left for it inside.
    # Axis and legend text in the primary ink, the same as the legend labels,
    # so all text on the figure is one colour.
    theme(axis.line        = element_line(colour = INK[["primary"]], linewidth = LW_AXIS),
          axis.ticks       = element_line(colour = INK[["primary"]], linewidth = LW_AXIS),
          axis.title       = element_text(colour = INK[["primary"]]),
          axis.text        = element_text(colour = INK[["primary"]]),
          legend.title     = element_text(colour = INK[["primary"]]),
          legend.position  = "top",
          legend.direction = "horizontal",
          legend.margin    = margin(0, 0, 0, 0),
          legend.box.spacing = unit(11, "pt"),
          legend.key.width = unit(8, "pt"),
          legend.key.height = unit(7, "pt"),
          legend.key.spacing.x = unit(4, "pt"),
          plot.margin = margin(4, 10, 4, 4))
  # Crosses (K_best = 1) are explained in the caption, not a second legend.
  # Where the colour is K_best itself, its "1" key is drawn as a cross.
  key_shape <- if (merge_shape && mark_K1) ifelse(lv == "1", 4, 16) else 16
  p + scale_shape_manual(values = shapes, guide = "none") +
    guides(colour = guide_legend(nrow = 1, override.aes = list(
             shape = key_shape, size = 1.8, alpha = 1)))
}

# BIC(second-best K) - BIC(K_best). Delta-BIC is by convention measured from
# the best model to the next-ranked one; which K it is compared against goes
# in the caption.
XLAB_RUNNERUP <- expression("BIC support for " * K[best] * " (" * Delta * "BIC)")

dp$K_best_f <- factor(dp$K_best, levels = names(K_COLOURS))

# KPOWER_PLOTS: regex on the figure name; unset writes every figure.
ONLY <- Sys.getenv("KPOWER_PLOTS", "")
wanted <- function(nm) !nzchar(ONLY) || grepl(ONLY, nm)

# One panel per family, highlighted against the rest of the simulations. The
# strips name the families, so there is no legend.
family_panels <- function(var, name) {
  n <- table(dp[[var]])
  evidence_plot(var, FAMILY_COLOURS, name, label_inside = TRUE, highlight = var) +
    facet_wrap(var, ncol = 1, labeller = as_labeller(function(g)
      sprintf("%s: %s (n = %s)", name, g,
              format(as.integer(n[g]), big.mark = ",")))) +
    theme(legend.position = "none", panel.spacing.y = unit(10, "pt"))
}
if (wanted("power_vs_evidence_highlight_inferred_family"))
  save_fig(family_panels("chosen_type", "Inferred family"),
           file.path(FIG_DIR, "power_vs_evidence_highlight_inferred_family.pdf"),
           width = "single", height = 8.4)

# Runner-up / K_best version split by simulated K, one panel above the other
# on a shared x-axis. No median trend: median_trend() pools the simulated Ks,
# so its lines would be the same in both panels.
split_plot <- evidence_plot("K_best_f", K_COLOURS, expression(K[best]),
    merge_shape = TRUE, x = "dBIC_runnerup", xlab = XLAB_RUNNERUP,
    mark_K1 = FALSE, trend = FALSE, label_inside = TRUE) +
  facet_wrap(~ true_K, ncol = 1,
             labeller = as_labeller(function(k) paste("Simulated K =", k))) +
  theme(panel.spacing.y = unit(10, "pt"))
if (wanted("power_vs_evidence_runnerup_by_Kbest_split_trueK"))
  save_fig(split_plot,
           file.path(FIG_DIR, "power_vs_evidence_runnerup_by_Kbest_split_trueK.pdf"),
           width = "single", height = 5.9)

# The same, with a column per true family. Colour is still inferred K_best, so
# family is carried by position. No grey background layer here: K_best = 1 is
# itself grey, so the two could not be told apart.
split_family_plot <- evidence_plot("K_best_f", K_COLOURS, expression(K[best]),
    merge_shape = TRUE, x = "dBIC_runnerup", xlab = XLAB_RUNNERUP,
    mark_K1 = FALSE, trend = FALSE, label_inside = TRUE) +
  facet_grid(true_K ~ true_type, labeller = labeller(
    true_K    = function(k) paste("Simulated K =", k),
    true_type = function(f) paste("True family:", f))) +
  theme(panel.spacing.x = unit(12, "pt"), panel.spacing.y = unit(10, "pt"))
if (wanted("power_vs_evidence_runnerup_by_Kbest_split_trueK_family"))
  save_fig(split_family_plot,
           file.path(FIG_DIR, "power_vs_evidence_runnerup_by_Kbest_split_trueK_family.pdf"),
           width = "double", height = 5.6)
