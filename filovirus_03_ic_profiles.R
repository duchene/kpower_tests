# kpower filovirus analysis -- IC-through-K overlays, all families per clade.
#
# Same figure layout as the other empirical datasets (rum, HBV; see
# emp_test/scripts/03_ic_profiles.R): every mixture family on one panel per
# clade, empirical profile bold with a point at each K, bootstrap replicates
# pooled behind as thin translucent lines, and K_best ringed and labelled with
# its power under that IC. The y-axis is delta-IC from the best model in each
# panel (see delta_ic()), not the raw IC.
#
# Input : results/filovirus/{ebola,marburg}_survey.rds   (filovirus_02)
# Output: results/filovirus/ic_profiles_{AIC,AICc,BIC}.{pdf,svg,png}
#         results/filovirus/ic_profiles_summary.csv
#
# Usage:  Rscript filovirus_03_ic_profiles.R

suppressPackageStartupMessages(library(ggplot2))
source("00_plot_theme.R")

in_dir    <- Sys.getenv("FILOVIRUS_DIR", file.path("results", "filovirus"))
out_dir   <- in_dir
ic_levels <- c("AIC", "AICc", "BIC")
DATASETS  <- c(ebola   = "Orthoebolavirus",
               marburg = "Orthomarburgvirus + Mengla/Dehong")

# Delta-IC transform. Empirical profiles: IC minus the lowest IC in the panel
# (all families and K), so the best model sits at 0. Bootstrap replicates are
# fits to different simulated alignments, so their absolute IC is not on the
# empirical scale; each replicate is shifted so its own minimum sits level with
# its family's empirical minimum, keeping the bundle beside its family's line
# while preserving its shape (which is all the replicates are there to show).
delta_ic <- function(e, s) {
  panel_min <- ave(e$value, e$dataset, FUN = function(x) min(x, na.rm = TRUE))
  fam_min   <- ave(e$value, e$dataset, e$family,
                   FUN = function(x) min(x, na.rm = TRUE))
  e$fam_offset <- fam_min - panel_min
  e$value <- e$value - panel_min
  if (!is.null(s)) {
    rep_min <- ave(s$value, s$dataset, s$family, s$replicate,
                   FUN = function(x) min(x, na.rm = TRUE))
    off <- e$fam_offset[match(paste(s$dataset, s$family),
                              paste(e$dataset, e$family))]
    s$value <- s$value - rep_min + off
  }
  list(e = e, s = s)
}

emp_rows <- list()
sim_rows <- list()
best_rows <- list()

for (px in names(DATASETS)) {
  rds <- file.path(in_dir, paste0(px, "_survey.rds"))
  if (!file.exists(rds)) stop("Missing ", rds, " - run filovirus_02 first.")
  r  <- readRDS(rds)
  ds <- DATASETS[[px]]

  for (fam in names(r$families)) {
    f <- r$families[[fam]]
    if (is.null(f$empirical) || !nrow(f$empirical) || all(is.na(f$empirical$BIC))) {
      message("Skipping ", ds, " ", fam, ": no usable empirical profile")
      next
    }
    emp_rows[[length(emp_rows) + 1]] <-
      data.frame(dataset = ds, family = fam, f$empirical[, c("K", ic_levels)])
    if (!is.null(f$sim_ic) && nrow(f$sim_ic))
      sim_rows[[length(sim_rows) + 1]] <-
        data.frame(dataset = ds, family = fam,
                   f$sim_ic[, c("K", "replicate", ic_levels)])
    for (ic in ic_levels) {
      pa <- f$power_all[[ic]]
      if (is.null(pa)) next
      kb <- pa$K_best
      best_rows[[length(best_rows) + 1]] <- data.frame(
        dataset = ds, family = fam, ic = ic, K = kb, power = pa$power,
        value = f$empirical[[ic]][match(kb, f$empirical$K)])
    }
  }
}

emp  <- do.call(rbind, emp_rows)
sim  <- if (length(sim_rows)) do.call(rbind, sim_rows) else NULL
best <- do.call(rbind, best_rows)

fams <- intersect(names(PALETTE_FAMILY), unique(emp$family))
emp$family  <- factor(emp$family,  levels = fams)
best$family <- factor(best$family, levels = fams)
emp$dataset  <- factor(emp$dataset,  levels = DATASETS)
best$dataset <- factor(best$dataset, levels = DATASETS)
if (!is.null(sim)) {
  sim$family  <- factor(sim$family,  levels = fams)
  sim$dataset <- factor(sim$dataset, levels = DATASETS)
}

for (ic in ic_levels) {
  e <- data.frame(emp[, c("dataset", "family", "K")], value = emp[[ic]])
  s <- if (is.null(sim)) NULL else
    data.frame(sim[, c("dataset", "family", "K", "replicate")], value = sim[[ic]])
  d <- delta_ic(e, s); e <- d$e; s <- d$s
  b <- best[best$ic == ic, ]
  b$value <- e$value[match(paste(b$dataset, b$family, b$K),
                           paste(e$dataset, e$family, e$K))]
  # Families sharing a K_best in the same panel would print their power labels
  # on top of each other; stack them upward in family order instead.
  b <- b[order(b$dataset, b$K, b$family), ]
  b$stack <- ave(seq_len(nrow(b)), b$dataset, b$K, FUN = seq_along)
  b$vjust <- -1.4 - 1.3 * (b$stack - 1)

  p <- ggplot(e, aes(K, value, colour = family))

  if (!is.null(s)) {
    s$grp <- paste(s$family, s$replicate)
    p <- p + geom_line(data = s, aes(group = grp), linewidth = LW_GRID, alpha = 0.18)
  }

  p <- p +
    geom_line(linewidth = 0.8) +
    geom_point(size = 1.4) +
    geom_point(data = b, shape = 21, size = 3.4, stroke = 0.9, fill = NA) +
    geom_text(data = b, aes(label = sprintf("%.0f%%", 100 * power), vjust = vjust),
              size = 2.6, show.legend = FALSE) +
    facet_wrap(~ dataset, scales = "free_y") +
    scale_colour_manual(values = PALETTE_FAMILY, drop = FALSE, name = NULL) +
    scale_x_continuous(breaks = sort(unique(e$K))) +
    labs(x = "Number of mixture categories (K)",
         y = bquote(Delta * .(ic) ~ "from best model")) +
    theme_kpower()

  save_fig(p, file.path(out_dir, sprintf("ic_profiles_%s.pdf", ic)),
           width = 9, height = 3.6)
}

write.csv(best[order(best$dataset, best$family, best$ic),
               c("dataset", "family", "ic", "K", "power")],
          file.path(out_dir, "ic_profiles_summary.csv"), row.names = FALSE)
message("Wrote ", file.path(out_dir, "ic_profiles_summary.csv"))
