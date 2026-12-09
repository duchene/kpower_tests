# Empirical IC-vs-K figure with a model-rank panel under each dataset.
#
# Top row   : delta-IC from the best model, as in
#             hbv_kpower/scripts/combined_ic_figures.R (empirical profile per
#             family, bootstrap replicate bundles, open circle = family K_best).
#             The single best model in each dataset (lowest IC over every
#             family x K) is marked with a filled, black-edged diamond.
# Bottom row: rank of every empirical fit (family x K) within the dataset by IC,
#             1 = best overall, so the winning model and the order of the
#             runners-up can be read off directly. The number beside each
#             family's K_best circle is kpower's power for that K_best under
#             the plotted IC. The best model is not marked again here: it is
#             the point at rank 1. Bootstrap replicates are not
#             ranked: each family simulates its own alignments, so their ICs are
#             not comparable across families.
#
# Local copy of the combined_ic_figures.R layout with this machine's paths;
# the original is left untouched.
#
#   Rscript empirical_ic_rank.R [BIC|AIC|AICc] [--selection-only]
#                                                  (default: all three ICs)
#
# --selection-only draws model selection alone: no bootstrap replicate lines
# and no power labels, and the files get a _selection suffix. Use it for AIC
# and AICc: every bootstrap replicate was simulated from the BIC-selected
# model, so where AIC / AICc select a different K their replicate bundle and
# power_all power do not describe the selected model (see power_all in ?kpower).
#
# Output: figures/empirical_ic_<run>/ic_rank_vs_K_combined_<IC>.{pdf,png,svg}
#           one row, 13.6 in wide (slides / drafts)
#         figures/empirical_ic/ic_rank_vs_K_combined_<IC>_manuscript.{pdf,png,svg}
#           2 x 2 datasets, 7.2 in (full page width)

suppressPackageStartupMessages({library(ggplot2); library(grid)})

SELECTION_ONLY <- "--selection-only" %in% commandArgs(TRUE)
SUFFIX <- if (SELECTION_ONLY) "_selection" else ""
ics <- local({
  a <- setdiff(commandArgs(TRUE), "--selection-only")
  if (length(a)) a else c("BIC", "AIC", "AICc")
})
stopifnot(all(ics %in% c("AIC", "AICc", "BIC")))

root   <- Sys.getenv("KPOWER_ROOT", "/home/rachel/kpower")
# Empirical run bundle to plot (all four datasets read from <run>/results/).
# Figures go to figures/empirical_ic_<run suffix>, e.g. empirical_ic_ml.
run    <- Sys.getenv("KPOWER_EMP_RUN", "hpc_empirical_ml")
emp    <- file.path(root, "kpower_tests", run, "results")
figdir <- file.path(root, "kpower_tests", "figures",
                    paste0("empirical_ic_", sub("^hpc_empirical_", "", run)))
dir.create(figdir, recursive = TRUE, showWarnings = FALSE)

palette <- c("+R" = "#440154", "+H" = "#21918C", "+T" = "#D4AC0D")
fams    <- names(palette)
base_theme <- theme_minimal(base_size = 12, base_family = "Arial") +
  theme(panel.grid.minor = element_blank(),
        strip.text       = element_text(face = "bold"),
        legend.position  = "bottom")

# Each dataset is either a `dir` of family_<X>/survey_result.rds files or a
# single `rds` holding every family.
datasets <- list(
  rum     = list(label = "Ruminant mitogenomes",
                 rds   = file.path(emp, "rum_survey.rds")),
  hbv     = list(label = "Hepatitis B virus",
                 rds   = file.path(emp, "hbv_survey.rds")),
  ebola   = list(label = "Orthoebolavirus",
                 rds   = file.path(emp, "ebola_survey.rds")),
  marburg = list(label = "Orthomarburgvirus + Mengla/Dehong",
                 rds   = file.path(emp, "marburg_survey.rds"))
)

collect <- function(ds, ic) {
  out <- list(empirical = list(), sim_ic = list(), K_best = list(), power = list())
  whole <- if (!is.null(ds$rds) && file.exists(ds$rds)) readRDS(ds$rds)
  for (mt in fams) {
    if (!is.null(ds$rds)) {
      fam <- whole$families[[mt]]
    } else {
      f <- file.path(ds$dir, paste0("family_", gsub("[^A-Za-z0-9]", "", mt)),
                     "survey_result.rds")
      if (!file.exists(f)) next
      fam <- readRDS(f)$families[[mt]]
    }
    if (is.null(fam) || is.null(fam$power_all[[ic]])) next
    out$empirical[[mt]] <- fam$empirical
    out$sim_ic[[mt]]    <- fam$sim_ic
    out$K_best[[mt]]    <- fam$power_all[[ic]]$K_best
    out$power[[mt]]     <- fam$power_all[[ic]]$power
  }
  out
}

# Delta-IC as in combined_ic_figures.R: empirical IC minus the dataset's best;
# each bootstrap replicate shifted so its own minimum sits level with its
# family's empirical minimum.
to_delta <- function(d, ic) {
  panel_min <- min(vapply(d$empirical, function(e) min(e[[ic]], na.rm = TRUE),
                          numeric(1)))
  for (mt in names(d$empirical)) {
    fam_min <- min(d$empirical[[mt]][[ic]], na.rm = TRUE)
    d$empirical[[mt]][[ic]] <- d$empirical[[mt]][[ic]] - panel_min
    s <- d$sim_ic[[mt]]
    if (!is.null(s) && nrow(s)) {
      rep_min <- ave(s[[ic]], s$replicate, FUN = function(x) min(x, na.rm = TRUE))
      s[[ic]] <- s[[ic]] - rep_min + (fam_min - panel_min)
      d$sim_ic[[mt]] <- s
    }
  }
  d
}

# Arial for plotmath symbols (the Delta in axis titles) as well as text.
sym <- grDevices::cairoSymbolFont("Arial", usePUA = FALSE)
save_all <- function(draw, stem, width, height) {
  grDevices::cairo_pdf(paste0(stem, ".pdf"), width = width, height = height,
                       symbolfamily = sym)
  draw(); invisible(dev.off())
  grDevices::png(paste0(stem, ".png"), width = width, height = height,
                 units = "in", res = 300, bg = "white", type = "cairo",
                 symbolfamily = sym)
  draw(); invisible(dev.off())
  grDevices::svg(paste0(stem, ".svg"), width = width, height = height, bg = "white",
                 symbolfamily = sym)
  draw(); invisible(dev.off())
}

for (ic in ics) {
  collected <- lapply(datasets, collect, ic = ic)
  keep <- names(collected)[vapply(collected, function(d) length(d$empirical) > 0,
                                  logical(1))]
  collected <- lapply(collected[keep], to_delta, ic = ic)
  # Panel letters a), b), c), ... in dataset order,
  # carried in the strip label.
  ds <- datasets[keep]
  for (i in seq_along(ds)) ds[[i]]$label <- paste0(letters[i], ")  ", ds[[i]]$label)
  lv <- vapply(ds, `[[`, character(1), "label")

  long <- function(field, cols) do.call(rbind, lapply(keep, function(nm) {
    x <- collected[[nm]][[field]]
    do.call(rbind, lapply(names(x), function(mt) {
      df <- x[[mt]]
      if (is.null(df) || !nrow(df)) return(NULL)
      data.frame(df[, c(cols, ic)], mix_type = mt, dataset = ds[[nm]]$label)
    }))
  }))

  emp  <- long("empirical", "K")
  emp  <- emp[!is.na(emp[[ic]]), ]
  sims <- long("sim_ic", c("replicate", "K"))
  emp$dataset  <- factor(emp$dataset, levels = lv)
  sims$dataset <- factor(sims$dataset, levels = lv)

  # Rank every (family, K) fit within its dataset; 1 = lowest IC.
  emp$rank <- ave(emp[[ic]], emp$dataset, FUN = function(x) rank(x, ties.method = "min"))

  best <- do.call(rbind, lapply(keep, function(nm) {
    d <- collected[[nm]]
    do.call(rbind, lapply(names(d$K_best), function(mt)
      data.frame(mix_type = mt, K = d$K_best[[mt]], power = d$power[[mt]],
                 dataset = ds[[nm]]$label)))
  }))
  best <- merge(best, emp, by = c("dataset", "mix_type", "K"))
  best$dataset <- factor(best$dataset, levels = lv)
  # Side of the K_best circle the power label sits on in the rank panel
  # (1 = right, -1 = left): right by default; when two families share a
  # K_best and sit within 3 ranks of each other the better-ranked one goes
  # left; left at the largest K, where a label on the right would leave the
  # panel.
  best$side <- ave(best$rank, best$dataset, best$K, FUN = function(r)
    if (length(r) > 1 && diff(range(r)) < 3)
      ifelse(rank(r, ties.method = "first") == 1, -1, 1) else 1)
  best$side[best$K == max(emp$K)] <- -1
  # The winning model per dataset: the rank-1 fit over every family x K.
  win <- emp[emp$rank == 1, ]

  k_breaks <- sort(unique(emp$K))
  fam_scale <- scale_colour_manual(name = "Mixture family", values = palette,
                                   breaks = fams)
  max_rank <- max(emp$rank)
  marks <- c(21, 23)
  names(marks) <- c(if (SELECTION_ONLY) "Best K per family"
                    else "Best K per family (number = power)",
                    "Best model overall")
  mark_scale <- scale_shape_manual(
    name = NULL, values = marks, breaks = names(marks), limits = names(marks),
    guide = guide_legend(order = 2, override.aes = list(
      colour = c("grey30", "black"), fill = c("white", "grey30"))))
  win_fill <- scale_fill_manual(values = palette, guide = "none")

  # One block = delta-IC panels over rank panels for a set of datasets, side
  # by side. `size` is the base font size; `subtitle` / `legend` toggle extras.
  block <- function(sets, size, subtitle = NULL, legend = TRUE, xlab = TRUE) {
    th <- theme_minimal(base_size = size, base_family = "Arial") +
      theme(panel.grid.minor = element_blank(),
            strip.text       = element_text(face = "bold", hjust = 0),
            legend.position  = "bottom",
            panel.border     = element_rect(fill = NA, colour = "grey70",
                                            linewidth = 0.4),
            panel.spacing    = unit(0.8, "lines"),
            # Stacking the delta-IC and rank rows does not widen the title
            # column for the free-y tick labels, so leave room explicitly.
            axis.title.y     = element_text(margin = margin(r = 1.2 * size)))
    pt <- size / 12                        # scale marks with the font
    e <- droplevels(emp[emp$dataset %in% sets, ])
    s <- droplevels(sims[sims$dataset %in% sets, ])
    b <- droplevels(best[best$dataset %in% sets, ])
    w <- droplevels(win[win$dataset %in% sets, ])

    p_ic <- ggplot() +
      (if (!SELECTION_ONLY)
        geom_line(data = s, aes(K, .data[[ic]], colour = mix_type,
                                group = interaction(mix_type, replicate)),
                  alpha = 0.15, linewidth = 0.35 * pt)) +
      geom_line(data = e, aes(K, .data[[ic]], colour = mix_type, group = mix_type),
                linewidth = 1.2 * pt) +
      geom_point(data = e, aes(K, .data[[ic]], colour = mix_type), size = 2.2 * pt) +
      geom_point(data = b, aes(K, .data[[ic]], colour = mix_type),
                 shape = 21, fill = "white", size = 4 * pt, stroke = 1.5 * pt) +
      geom_point(data = w, aes(K, .data[[ic]], fill = mix_type), shape = 23,
                 colour = "black", size = 4.2 * pt, stroke = 1 * pt) +
      facet_wrap(~ dataset, nrow = 1, scales = "free_y") +
      fam_scale + win_fill +
      scale_x_continuous(breaks = k_breaks) +
      # "40K" not "40000": five-digit ticks crowd the axis title at 7.2 in.
      scale_y_continuous(labels = scales::label_number(scale_cut = scales::cut_short_scale())) +
      labs(x = NULL, y = bquote(Delta * .(ic) ~ "from best model"),
           subtitle = subtitle) +
      th +
      theme(legend.position = "none",
            plot.subtitle = element_text(size = 0.75 * size, colour = "grey30"))

    p_rank <- ggplot(e, aes(K, rank, colour = mix_type)) +
      geom_hline(yintercept = 1, linewidth = 0.3, colour = "grey60", linetype = 2) +
      geom_line(aes(group = mix_type), linewidth = 1.2 * pt) +
      geom_point(size = 2.2 * pt) +
      # Shape is mapped (not set) on the two marker layers so they get a
      # legend of their own; they are kept out of the family colour legend.
      # The best-model diamond is drawn in the delta-IC row only; its legend
      # key comes from the shape scale's limits.
      geom_point(data = b, aes(shape = names(marks)[1]), fill = "white",
                 size = 4 * pt, stroke = 1.5 * pt,
                 show.legend = c(colour = FALSE, shape = TRUE)) +
      # Power for each family's K_best, in the family colour, on a white
      # ground so it reads where it crosses a line.
      (if (!SELECTION_ONLY)
        geom_label(data = b, aes(x = K + 0.3 * side, label = sprintf("%.2f", power),
                                 hjust = ifelse(side > 0, 0, 1)),
                   size = 0.8 * size / .pt, fontface = "bold", fill = "white",
                   border.colour = NA, label.padding = unit(0.1, "lines"),
                   show.legend = FALSE)) +
      facet_wrap(~ dataset, nrow = 1) +
      fam_scale + win_fill + mark_scale +
      scale_x_continuous(breaks = k_breaks) +
      scale_y_reverse(breaks = unique(c(1, seq(5, max_rank, by = 5))),
                      limits = c(max_rank, 1), expand = expansion(add = 2)) +
      coord_cartesian(clip = "off") +
      labs(x = if (xlab) "Number of mixture categories (K)" else NULL,
           y = bquote(.(ic) ~ "rank (1 = best)")) +
      th +
      theme(strip.text = element_blank(),
            legend.position = if (legend) "bottom" else "none")

    g <- gtable:::rbind.gtable(ggplotGrob(p_ic), ggplotGrob(p_rank), size = "max")
    # Give the delta-IC row more height than the rank row.
    rows <- sort(unique(g$layout$t[grep("^panel", g$layout$name)]))
    g$heights[rows[1]] <- unit(1.4, "null")
    g
  }

  draw_g <- function(g) function() { grid.newpage(); grid.draw(g) }

  # Wide: all datasets in one row (slides / drafts).
  sub <- paste(vapply(keep, function(nm) {
    d <- collected[[nm]]
    sprintf("%s: %s", ds[[nm]]$label,
            paste(vapply(names(d$power), function(mt)
              sprintf("%s %.2f", mt, d$power[[mt]]), character(1)), collapse = ", "))
  }, character(1)), collapse = "\n")
  stem <- file.path(figdir, sprintf("ic_rank_vs_K_combined_%s%s", ic, SUFFIX))
  save_all(draw_g(block(lv, 12)),
           stem, width = 3.4 * length(keep), height = 8.5)
  message("wrote ", stem, ".{pdf,png,svg}")

  # Manuscript: 2 x 2 datasets at full page width.
  pairs <- split(lv, ceiling(seq_along(lv) / 2))
  blocks <- lapply(seq_along(pairs), function(i)
    block(pairs[[i]], 9, legend = i == length(pairs), xlab = i == length(pairs)))
  g_ms <- do.call(gtable:::rbind.gtable, c(blocks, size = "max"))
  stem <- file.path(figdir, sprintf("ic_rank_vs_K_combined_%s_manuscript%s", ic, SUFFIX))
  save_all(draw_g(g_ms), stem, width = 7.2, height = 3.6 * length(pairs) + 0.4)
  message("wrote ", stem, ".{pdf,png,svg}")
  if (!SELECTION_ONLY) message("  Power (", ic, "):\n  ", gsub("\n", "\n  ", sub))
}
