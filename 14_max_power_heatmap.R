# kpower simulation tests -- Step 14: proportion of simulations at maximal power
#
# For each simulated alignment (scenario x rep), take kpower's reported power
# for the BIC-selected model: within the cross-family BIC winner on the
# empirical alignment, power_all$BIC$power = fraction of bootstrap replicates
# (simulated from that family at K_best) whose refit recovers K_best under BIC.
# This is the within-family power, not summary.csv's power_BIC (merged across
# families and biased -- see 03_plot_power.R).
#
# A rep has "maximal power" when power == 1 (all B replicates recover K_best).
# Cell value = proportion of reps per scenario with maximal power. Reps whose
# survey_result.rds has no BIC power are dropped from the denominator.
#
# Note this says nothing about whether K_best is the TRUE model -- compare
# with power_heatmap_BIC (03) for that.
#
# Outputs:
#   results/max_power.csv            per-rep power and max-power flag
#   results/max_power_heatmap.{pdf,svg,png}
#     rows = (family, class), columns = length, fill = proportion of reps at power 1;
#     one panel per K.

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

ROW_LEVELS <- c("+R sep", "+R close", "+H sep", "+H close", "+T sep", "+T close")
TOL <- 1e-9

# Power threshold for a "high power" rep: 1 (default) = all B replicates
# recover K_best. Set KPOWER_POWER_THRESHOLD (e.g. 0.8) for a looser cut;
# outputs then get a _ge{threshold} suffix.
THRESH <- as.numeric(Sys.getenv("KPOWER_POWER_THRESHOLD", "1"))
SUFFIX <- if (THRESH >= 1) "" else sprintf("_ge%s", format(THRESH))

rds_files <- Sys.glob(file.path(OUT_BASE, "[RHT]_K*", "rep_*",
                                "survey_result.rds"))
if (length(rds_files) == 0)
  stop("No survey_result.rds found. Run 02_run_kpower_tests.R first.")

d <- do.call(rbind, lapply(rds_files, function(f) {
  r   <- readRDS(f)
  fam <- r$best$mix_type
  pa  <- r$families[[fam]]$power_all$BIC
  if (is.null(pa) || is.null(pa$power) || is.na(pa$power)) return(NULL)
  scn <- basename(dirname(dirname(f)))
  data.frame(
    scenario    = scn,
    rep         = as.integer(sub("rep_", "", basename(dirname(f)))),
    true_type   = paste0("+", substr(scn, 1, 1)),
    true_K      = as.integer(sub("^[RHT]_K([0-9]+)_.*", "\\1", scn)),
    tag         = sub("^[RHT]_K[0-9]+_([a-z]+)_L.*", "\\1", scn),
    seq_length  = as.integer(sub(".*_L([0-9]+)$", "\\1", scn)),
    chosen_type = fam,
    K_best      = pa$K_best,
    power       = pa$power,
    max_power   = pa$power >= THRESH - TOL
  )
}))
write.csv(d, file.path(OUT_BASE, paste0("max_power", SUFFIX, ".csv")), row.names = FALSE)
message(sprintf("%d of %d simulations usable.", nrow(d), length(rds_files)))

hd <- aggregate(cbind(k = as.integer(max_power), n = 1L) ~
                  true_type + true_K + tag + seq_length, data = d, FUN = sum)
hd$prop      <- hd$k / hd$n
hd$row_label <- factor(paste0(hd$true_type, " ", hd$tag), levels = ROW_LEVELS)
hd$ink       <- label_ink_for_fill(hd$prop)

p <- ggplot(hd, aes(factor(seq_length), row_label, fill = prop)) +
  geom_tile(colour = "white", linewidth = 0.6) +
  geom_text(aes(label = sprintf("%.1f", prop), colour = I(ink)),
            size = 2.4) +
  facet_wrap(~ paste("K =", true_K), ncol = 1) +
  scale_fill_gradientn(colours = SEQ_COLOURS, limits = c(0, 1),
                       name = if (THRESH >= 1) "Proportion of\nreps with\npower = 1 (BIC)"
                              else sprintf("Proportion of\nreps with\npower >= %s (BIC)",
                                           format(THRESH))) +
  scale_y_discrete(limits = rev) +
  guides(fill = guide_colourbar(title.position = "top", barwidth = 0.4,
                                barheight = 8, ticks.colour = NA)) +
  labs(x = "Sequence length (sites)", y = NULL) +
  theme_kpower(grid = "none") +
  theme(axis.ticks = element_blank(),
        legend.position  = "right",
        legend.direction = "vertical",
        legend.key.width = unit(8, "pt"))

save_fig(p, file.path(OUT_BASE, paste0("max_power_heatmap", SUFFIX, ".pdf")),
         width = "onehalf", height = 6.0)
