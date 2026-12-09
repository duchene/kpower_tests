# Step 9: HBV (a) and Marburg (b) gene maps stacked into one figure.
#
# Reads the ggplot objects 08_gene_map.R caches (run it for hbv and marburg
# first, with the same KPOWER_SMOOTH) and stacks them with their columns
# aligned, each under a bold header ("a)  Hepatitis B virus") in the style of
# the 07_empirical_ic_rank.R manuscript figure, with a gap between the blocks.
# Panel heights are in each plot's own y units, so the gene-map rows and the
# 0-1 tracks keep the same height in both panels.
#
#   Rscript analysis/09_gene_map_combined.R
#   KPOWER_SMOOTH=1 Rscript analysis/09_gene_map_combined.R    unsmoothed (_nosmooth)
#
# "_ml" in the file names marks the final empirical run, in which every fit
# optimised its own ML tree.
#
# Output: figures/gene_map_hbv_marburg_ml[_nosmooth].{pdf,svg,png}            (maps only)
#         figures/gene_map_hbv_marburg_ml[_nosmooth]_mixtures.{pdf,svg,png}   (with +T/+H/+R)
#         figures/gene_map_hbv_marburg_ml[_nosmooth]_T.{pdf,svg,png}          (with +T only)

source(file.path(local({
  f <- sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE))
  if (length(f)) dirname(normalizePath(f)) else getwd()
}), "00_paths.R"))
source(file.path(ANALYSIS_DIR, "00_plot_theme.R"))

# 300 dpi PNGs: at 600 dpi the full-page figure is 4320 x 5520 px, heavier
# than a LaTeX draft needs. KPOWER_FIG_DPI still overrides.
if (!nzchar(Sys.getenv("KPOWER_FIG_DPI"))) FIG_PNG_DPI <- 300

tag     <- "ml"
fig_dir <- FIG_DIR
# Same KPOWER_SMOOTH suffix as 08_gene_map.R (1 = unsmoothed).
smooth_env <- Sys.getenv("KPOWER_SMOOTH")
sfx <- if (!nzchar(smooth_env)) "" else if (smooth_env == "1") "_nosmooth" else paste0("_w", smooth_env)
panels  <- c(hbv = "Hepatitis B virus",
             marburg = "Orthomarburgvirus + M\u011bngl\u00e0/Dehong")
headers <- paste0(letters[seq_along(panels)], ")  ", panels)

plots <- lapply(names(panels), function(d)
  readRDS(file.path(CACHE_DIR, paste0("gene_map_", d, sfx, ".rds"))))

HEADER_H <- unit(14, "pt")   # header row
GAP_H    <- unit(12, "pt")   # space above every block but the first

# Header row across the full width, left-aligned with the row labels.
add_header <- function(g, label, gap) {
  g <- gtable::gtable_add_rows(g, HEADER_H, 0)
  g <- gtable::gtable_add_grob(
    g, grid::textGrob(label, x = unit(2, "pt"), hjust = 0, vjust = 0.5,
                      gp = grid::gpar(fontfamily = FIG_FONT, fontface = "bold",
                                      fontsize = 8, col = INK[["primary"]])),
    t = 1, l = 1, r = ncol(g), clip = "off", name = "header")
  if (gap) g <- gtable::gtable_add_rows(g, GAP_H, 0)
  g
}

# A single-panel plot's panel is 1null tall, so two stacked maps would get
# equal panels whatever their content. Size it by its y range instead, as
# facet_grid(space = "free_y") already does for the faceted mixtures plots,
# so boxes come out the same height in both panels.
panel_by_range <- function(g, plot) {
  i <- g$layout$t[g$layout$name == "panel"]
  if (length(i) == 1)
    g$heights[i] <- unit(diff(ggplot_build(plot)$layout$panel_params[[1]]$y.range), "null")
  g
}

# Grobs are laid out on a cairo device so text is measured in Arial (the
# default device here is PostScript, which has no Arial metrics).
stack <- function(which, edit = identity) {
  fig_cairo_pdf(tempfile(fileext = ".pdf"))
  on.exit(grDevices::dev.off())
  grobs <- lapply(seq_along(plots), function(i) {
    pl <- edit(plots[[i]][[which]])
    add_header(panel_by_range(ggplotGrob(pl), pl), headers[i], gap = i > 1)
  })
  do.call(rbind, c(grobs, size = "max"))
}

# Maps only: the two single figures' heights plus the headers. Mixtures: 7 in,
# so that with a caption it fits a page of text (about 9 in) even when LaTeX
# scales the 7.2 in width down to a narrower \textwidth.
save_fig(stack("map"), file.path(fig_dir, paste0("gene_map_hbv_marburg_", tag, sfx, ".pdf")),
         width = "double",
         height = sum(vapply(plots, function(x) x$height[["map"]], 0)) + 0.55)
MIX_H <- 7
g_mix <- stack("mixtures")
save_fig(g_mix, file.path(fig_dir, paste0("gene_map_hbv_marburg_", tag, sfx, "_mixtures.pdf")),
         width = "double", height = MIX_H)

# +T only: the mixtures figure without its +H and +R tracks. Each layer keeps
# only its rows in the map and +T facets (layers are cloned, so the saved
# plots are untouched), and facet_grid drops the two emptied facets.
tree_only <- function(p) {
  p$layers <- lapply(p$layers, function(l) {
    if (!is.data.frame(l$data) || !"track" %in% names(l$data)) return(l)
    keep <- grepl("^(map$|\\+T)", as.character(l$data$track))
    # Levels are kept, so the facets stay in their original order.
    ggproto(NULL, l, data = l$data[keep, , drop = FALSE])
  })
  p
}
# Height that keeps the mixtures figure's scale: its fixed rows (axes, gaps,
# headers) in inches, plus its panel rows at the same inches per y unit.
row_heights <- function(g) {
  fig_cairo_pdf(tempfile(fileext = ".pdf"))
  on.exit(grDevices::dev.off())
  nul <- grid::unitType(g$heights) == "null"
  c(fixed = grid::convertHeight(sum(g$heights[!nul]), "in", valueOnly = TRUE),
    null  = sum(as.numeric(g$heights[nul])))
}
g_tree <- stack("mixtures", tree_only)
h_mix  <- row_heights(g_mix)
h_tree <- row_heights(g_tree)
save_fig(g_tree, file.path(fig_dir, paste0("gene_map_hbv_marburg_", tag, sfx, "_T.pdf")),
         width = "double",
         height = h_tree[["fixed"]] + h_tree[["null"]] * (MIX_H - h_mix[["fixed"]]) / h_mix[["null"]])
