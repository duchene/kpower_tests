# kpower simulation tests -- Step 12: reported power vs BIC support for K_best
#
# One point per simulated alignment (scenario x rep). Within kpower's chosen
# family (the cross-family BIC winner on the empirical alignment):
#   power -- kpower's reported power for that family's K_best under BIC
#            (power_all$BIC$power)
#   dBIC  -- BIC(K_best - 1) - BIC(K_best): how strongly the data support the
#            last class added. When K_best = 1 there is no smaller model, so
#            dBIC = BIC(2) - BIC(1) instead (support for NOT adding a class);
#            those points are drawn as crosses, the rest as dots.
# dBIC approximates 2 ln Bayes factor (Raftery 1995, doi:10.2307/271063); the
# dashed line at 10 is Kass & Raftery's (1995,
# doi:10.1080/01621459.1995.10476572) "very strong" threshold.
# Why not the runner-up K: that is usually K_best + 1, which barely improves
# lnL, so its dBIC is almost entirely BIC's parameter penalty -- ~38 ln(n) per
# extra +H/+T class (a new branch-length set / tree) but only 2 ln(n) per +R
# class. It measured family parameter counts, not evidence. (In the 100-rep
# suite the runner-up is K_best + 1 in 6,347 of 7,200 simulations.)
#
# Outputs:
#   results/power_vs_evidence.csv
#   results/power_vs_evidence.{pdf,svg,png}            coloured by true family
#   results/power_vs_evidence_by_Kbest.{pdf,svg,png}   coloured by inferred K_best
#   results/power_vs_evidence_by_trueK.{pdf,svg,png}   coloured by simulated K
#   results/power_vs_evidence_runnerup{,_by_Kbest}.{pdf,svg,png}
#     x = BIC(second-best K) - BIC(K_best) instead; K_best = 1 needs no special
#     case there, so every point is a dot.
#   results/power_vs_evidence_runnerup_by_Kbest_split_trueK.{pdf,svg,png}
#     the runner-up / K_best version, one panel per simulated K, stacked.
#   results/power_vs_evidence_highlight_{true,inferred}_family.{pdf,svg,png}
#     one panel per family, that family in colour over every other simulation
#     in grey, so each family's cluster can be read without the others on top.
#     "Inferred" is kpower's chosen family (the one power is reported for).
#   results/power_vs_evidence_runnerup_by_Kbest_split_trueK_family.{pdf,svg,png}
#     the split figure with a column per true family: colour stays inferred
#     K_best and the family is read from the column.
# KPOWER_PLOTS=<regex> writes only the figures whose name matches.
# Every version except the split one overlays the median power per colour
# group (one bin between each pair of x-axis ticks) on the point cloud.
#
# Power is bunched near 1, so the y-axis is arcsine-square-root scaled (spreads
# out 0.9-1 and, unlike logit, keeps exact 0 and 1 finite). Labels stay on the
# proportion scale.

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

rds_files <- Sys.glob(file.path(OUT_BASE, "[RHT]_K*", "rep_*",
                                "survey_result.rds"))
if (length(rds_files) == 0)
  stop("No survey_result.rds found. Run 02_run_kpower_tests.R first.")

rows <- lapply(rds_files, function(f) {
  r   <- readRDS(f)
  fam <- r$best$mix_type
  fr  <- r$families[[fam]]
  pa  <- fr$power_all$BIC
  emp <- fr$empirical[!is.na(fr$empirical$BIC), ]
  if (is.null(pa) || nrow(emp) < 2) return(NULL)
  kb   <- pa$K_best
  kref <- if (kb > 1) kb - 1 else 2
  dbic <- emp$BIC[emp$K == kref] - emp$BIC[emp$K == kb]
  if (length(dbic) != 1) return(NULL)
  others <- emp[emp$K != kb, ]
  ru     <- others[which.min(others$BIC), ]
  scn <- basename(dirname(dirname(f)))
  data.frame(
    scenario     = scn,
    rep          = as.integer(sub("rep_", "", basename(dirname(f)))),
    true_type    = paste0("+", substr(scn, 1, 1)),
    true_K       = as.integer(sub("^[RHT]_K([0-9]+)_.*", "\\1", scn)),
    seq_length   = as.integer(sub(".*_L([0-9]+)$", "\\1", scn)),
    chosen_type  = fam,
    K_best       = pa$K_best,
    power        = pa$power,
    comparison   = if (kb > 1) "K_best vs K_best - 1" else "K_best = 1 vs K = 2",
    dBIC         = dbic,
    runnerup_K   = ru$K,
    dBIC_runnerup = ru$BIC - emp$BIC[emp$K == kb]
  )
})
d <- do.call(rbind, rows)
write.csv(d, file.path(OUT_BASE, "power_vs_evidence.csv"), row.names = FALSE)
message(sprintf("%d of %d simulations usable.", nrow(d), length(rds_files)))

# Family colours match the empirical delta-IC figures (combined_ic_figures.R).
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
median_trend <- function(df, x, group, by = NULL) {
  # by = <column>: a separate set of trend lines per value of that column
  # (for figures faceted by it); the thresholds then apply within each value.
  if (!is.null(by)) {
    out <- lapply(split(df, df[[by]], drop = TRUE), function(g) {
      tr <- median_trend(g, x, group)
      if (is.null(tr)) return(NULL)
      tr[[by]] <- g[[by]][1]
      tr
    })
    return(do.call(rbind, out))
  }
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
                          label_inside = FALSE, highlight = NULL,
                          data = dp, trend_by = NULL, breaks = X_BREAKS) {
  # mark_K1 = FALSE: K_best = 1 is drawn as a dot like every other point. Used
  # for the second-best-K axis, where K_best = 1 is not a different comparison.
  # label_inside = TRUE: the threshold label sits at the foot of the line
  # instead of above the panel, where a facet strip would be in its way.
  # highlight = <column>: for figures the caller facets by that column. Every
  # simulation is also drawn in grey beneath the coloured points; that layer
  # has no such column, so it repeats in each of its panels.
  # data: the simulations to draw (default all). trend_by: see median_trend().
  # breaks: x-axis ticks; narrow side-by-side panels pass a sparser set.
  dp <- data
  shapes <- if (mark_K1) SHAPES else setNames(c(16, 16), names(SHAPES))
  lv <- levels(droplevels(factor(dp[[colour_var]])))
  tr <- if (trend) median_trend(dp, x, colour_var, by = trend_by)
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
                       breaks = breaks,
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
dp$true_K_f <- factor(dp$true_K, levels = names(K_COLOURS))

plots <- list(
  power_vs_evidence = evidence_plot("true_type", FAMILY_COLOURS, "True family"),
  power_vs_evidence_by_Kbest = evidence_plot("K_best_f", K_COLOURS,
    expression(K[best]), merge_shape = TRUE),
  power_vs_evidence_by_trueK = evidence_plot("true_K_f", K_COLOURS, "Simulated K"),
  # dBIC against the second-best K: K_best = 1 is an ordinary point here.
  power_vs_evidence_runnerup = evidence_plot("true_type", FAMILY_COLOURS,
    "True family", x = "dBIC_runnerup", xlab = XLAB_RUNNERUP, mark_K1 = FALSE),
  power_vs_evidence_runnerup_by_Kbest = evidence_plot("K_best_f", K_COLOURS,
    expression(K[best]), merge_shape = TRUE, x = "dBIC_runnerup",
    xlab = XLAB_RUNNERUP, mark_K1 = FALSE)
)
# KPOWER_PLOTS: regex on the figure name; unset writes every figure.
ONLY <- Sys.getenv("KPOWER_PLOTS", "")
wanted <- function(nm) !nzchar(ONLY) || grepl(ONLY, nm)

for (nm in Filter(wanted, names(plots)))
  save_fig(plots[[nm]], file.path(OUT_BASE, paste0(nm, ".pdf")),
           width = "single", height = 3.2)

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
highlights <- list(
  power_vs_evidence_highlight_true_family = family_panels("true_type", "True family"),
  power_vs_evidence_highlight_inferred_family = family_panels("chosen_type", "Inferred family")
)
for (nm in Filter(wanted, names(highlights)))
  save_fig(highlights[[nm]], file.path(OUT_BASE, paste0(nm, ".pdf")),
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
           file.path(OUT_BASE, "power_vs_evidence_runnerup_by_Kbest_split_trueK.pdf"),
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
           file.path(OUT_BASE, "power_vs_evidence_runnerup_by_Kbest_split_trueK_family.pdf"),
           width = "double", height = 5.6)

# --- Supplementary: the three families side by side, per simulated K ----------
# Every combination of
#   panels   true family / inferred (kpower's chosen) family
#   x-axis   dBIC vs K_best - 1 / dBIC vs the second-best K
#   colour   byfamily: the panel's family over the other simulations of that
#            K in grey, with its median trend / byKbest: inferred K_best
# each drawn for simulated K = 2, K = 3, and both (K = 2 above K = 3).
# Written to <results>/supp_power_vs_evidence/power_vs_evidence_families_
# <simK>_<panels>_<x-axis>_<colour>.{pdf,svg,png}.
SUPP_DIR <- file.path(OUT_BASE, "supp_power_vs_evidence")
SUPP_PANELS <- list(truefamily     = c("true_type",   "True family"),
                    inferredfamily = c("chosen_type", "Inferred family"))
SUPP_AXES <- list(
  # Decade ticks only: a third-of-a-page panel has no room for the 3s.
  dBIC     = list(x = "dBIC", mark_K1 = TRUE,
                  xlab = expression(Delta * "BIC supporting inferred " * K[best]),
                  breaks = c(0, 1, 10, 100, 1000, 10000)),
  runnerup = list(x = "dBIC_runnerup", mark_K1 = FALSE, xlab = XLAB_RUNNERUP,
                  breaks = X_BREAKS))

family_row <- function(panels, axis, colour, K = NULL) {
  var  <- SUPP_PANELS[[panels]][1]
  name <- SUPP_PANELS[[panels]][2]
  ax   <- SUPP_AXES[[axis]]
  dat  <- if (is.null(K)) dp else dp[dp$true_K == K, ]
  p <- if (colour == "byfamily")
    evidence_plot(var, FAMILY_COLOURS, name, x = ax$x, xlab = ax$xlab,
                  mark_K1 = ax$mark_K1, breaks = ax$breaks, data = dat,
                  label_inside = TRUE, highlight = var,
                  trend_by = if (is.null(K)) "true_K") +
      theme(legend.position = "none")
  else
    # No median trend, as in the split figures above; no grey layer either
    # (K_best = 1 is itself grey).
    evidence_plot("K_best_f", K_COLOURS, expression(K[best]),
                  merge_shape = TRUE, x = ax$x, xlab = ax$xlab,
                  mark_K1 = ax$mark_K1, breaks = ax$breaks, data = dat,
                  trend = FALSE, label_inside = TRUE)
  if (is.null(K)) {
    lab <- setNames(list(function(k) paste("Simulated K =", k),
                         function(f) paste0(name, ": ", f)),
                    c("true_K", var))
    p <- p + facet_grid(reformulate(var, "true_K"),
                        labeller = do.call(labeller, lab))
  } else {
    n <- table(dat[[var]])
    p <- p + facet_wrap(var, nrow = 1, labeller = as_labeller(function(g)
      sprintf("%s: %s (n = %s)", name, g,
              format(as.integer(n[g]), big.mark = ",", trim = TRUE))))
  }
  # Wide column gap: the "10,000" tick label overhangs the panel's right edge.
  p + theme(panel.spacing.x = unit(22, "pt"), panel.spacing.y = unit(10, "pt"))
}

supp <- expand.grid(K = c("2", "3", "2-3"), panels = names(SUPP_PANELS),
                    axis = names(SUPP_AXES), colour = c("byfamily", "byKbest"),
                    stringsAsFactors = FALSE)
supp$name <- sprintf("power_vs_evidence_families_simK%s_%s_%s_%s",
                     supp$K, supp$panels, supp$axis, supp$colour)
supp <- supp[vapply(supp$name, wanted, logical(1)), ]
if (nrow(supp) > 0) dir.create(SUPP_DIR, showWarnings = FALSE)
for (i in seq_len(nrow(supp))) {
  both <- supp$K[i] == "2-3"
  p <- family_row(supp$panels[i], supp$axis[i], supp$colour[i],
                  K = if (!both) as.integer(supp$K[i]))
  save_fig(p, file.path(SUPP_DIR, paste0(supp$name[i], ".pdf")),
           width = "double",
           height = (if (both) 5.3 else 2.9) +
                    (if (supp$colour[i] == "byKbest") 0.3 else 0))
}
