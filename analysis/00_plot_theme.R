# Shared figure style: ink colours, widths, fonts, theme and save helpers, so
# that every figure is typographically consistent. Sourced by the plotting
# scripts (04-06, 08, 09). Reads and writes nothing. Colour ramps and family
# colours are defined in the scripts that use them.
#
# Environment variables:
#   KPOWER_FIG_TITLES=1  draw in-figure titles (default: off; captions belong
#                        in the manuscript)
#   KPOWER_FIG_DPI=<n>   raster resolution for the PNG copies (default 600)
#   KPOWER_FIG_FONT      font family (default Arial)

suppressPackageStartupMessages({
  library(ggplot2)
  library(scales)
})

# --- Ink ---------------------------------------------------------------------
# Text and structural ink. Text never wears the series colour.
INK <- c(primary = "#1A1A1A", secondary = "#4D4D4D",
         muted   = "#767676", grid      = "#E4E4E4")

# --- Figure geometry --------------------------------------------------------
# Journal column widths in inches (88 / 140 / 183 mm).
FIG_WIDTH <- c(single = 3.46, onehalf = 5.51, double = 7.20)

fig_width <- function(w) if (is.character(w)) unname(FIG_WIDTH[[w]]) else w

# --- Theme ------------------------------------------------------------------
# Sized for final print size: no post-hoc scaling, so 8 pt here is 8 pt on the
# page. Recessive grid, no panel border, no grey strip boxes.
# --- Journal requirements (Systematic Biology / OUP) -------------------------
# Common sans-serif only (Helvetica / Arial), and line strokes >= 0.5 pt with
# 1 pt recommended. ggplot linewidth is not in points: one unit draws .pt
# lwd, and one lwd is 1/96 in (~0.75 pt), so pt_lw() converts.
FIG_FONT <- Sys.getenv("KPOWER_FIG_FONT", "Arial")
pt_lw    <- function(pt) pt / (ggplot2::.pt * 72.27 / 96)
LW_AXIS  <- pt_lw(1.0)    # axis lines, ticks, reference lines
LW_GRID  <- pt_lw(0.5)    # background grid: the journal minimum, kept light
update_geom_defaults("text",  list(family = FIG_FONT))
update_geom_defaults("label", list(family = FIG_FONT))
# Plotmath symbols (the Delta in axis titles) come from the device's symbol
# font, not the text family, so the cairo devices are given Arial for it too.
FIG_SYMBOL <- grDevices::cairoSymbolFont(FIG_FONT, usePUA = FALSE)
fig_cairo_pdf <- function(...) grDevices::cairo_pdf(..., symbolfamily = FIG_SYMBOL)
fig_svg       <- function(...) grDevices::svg(..., symbolfamily = FIG_SYMBOL)

theme_kpower <- function(base_size = 8, grid = c("y", "both", "none")) {
  grid <- match.arg(grid)
  th <- theme_minimal(base_size = base_size, base_family = FIG_FONT) +
    theme(
      text             = element_text(colour = INK[["primary"]]),
      plot.title       = element_text(size = base_size + 1, face = "bold",
                                      hjust = 0, margin = margin(b = 3)),
      plot.subtitle    = element_text(size = base_size - 0.5,
                                      colour = INK[["secondary"]],
                                      margin = margin(b = 5)),
      plot.caption     = element_text(size = base_size - 1,
                                      colour = INK[["muted"]], hjust = 0),
      axis.title       = element_text(size = base_size,
                                      colour = INK[["secondary"]]),
      axis.text        = element_text(size = base_size - 1,
                                      colour = INK[["secondary"]]),
      axis.ticks       = element_line(colour = INK[["grid"]], linewidth = LW_AXIS),
      axis.ticks.length = unit(2, "pt"),
      panel.grid.minor = element_blank(),
      panel.grid.major = element_line(colour = INK[["grid"]], linewidth = LW_GRID),
      panel.spacing    = unit(7, "pt"),
      strip.text       = element_text(size = base_size, face = "bold",
                                      colour = INK[["primary"]],
                                      margin = margin(2, 2, 2, 2)),
      strip.background = element_blank(),
      legend.position  = "bottom",
      legend.title     = element_text(size = base_size - 1,
                                      colour = INK[["secondary"]]),
      legend.text      = element_text(size = base_size - 1),
      legend.key.height = unit(8, "pt"),
      legend.key.width  = unit(14, "pt"),
      legend.margin    = margin(t = 0),
      plot.margin      = margin(4, 6, 4, 4)
    )
  if (grid == "y")    th <- th + theme(panel.grid.major.x = element_blank())
  if (grid == "none") th <- th + theme(panel.grid.major = element_blank())
  th
}

# --- Title control ----------------------------------------------------------
# Manuscript figures carry their explanation in the caption, not burned into
# the artwork. Set KPOWER_FIG_TITLES=1 to draw them while working.
FIG_TITLES <- Sys.getenv("KPOWER_FIG_TITLES", "0") == "1"

fig_labs <- function(..., title = NULL, subtitle = NULL) {
  if (!FIG_TITLES) { title <- NULL; subtitle <- NULL }
  labs(..., title = title, subtitle = subtitle)
}

# --- Saving -----------------------------------------------------------------
# Every single-page figure is written three ways from one plot object, at the
# same physical size, so the three copies are the same figure and not three
# re-layouts of it:
#   .pdf  cairo_pdf, which embeds fonts (the default pdf() device does not, and
#         unembedded fonts are the most common reason a journal bounces a
#         vector figure)
#   .svg  vector, for editing in Illustrator / Inkscape / a browser
#   .png  raster at FIG_PNG_DPI, for slides and for previewing in tools that
#         will not render a PDF
FIG_PNG_DPI <- as.numeric(Sys.getenv("KPOWER_FIG_DPI", "600"))

save_fig <- function(p, path, width = "single", height = 3.0) {
  w <- fig_width(width)
  ggsave(path, p, width = w, height = height, units = "in",
         device = fig_cairo_pdf)
  # svglite is not installed here; grDevices::svg() is the cairo SVG device.
  ggsave(sub("\\.pdf$", ".svg", path), p, width = w, height = height,
         units = "in", device = fig_svg, bg = "white")
  ggsave(sub("\\.pdf$", ".png", path), p, width = w, height = height,
         units = "in", dpi = FIG_PNG_DPI, bg = "white")
  message("  ", sub("\\.pdf$", ".{pdf,svg,png}", basename(path)),
          sprintf("  (%.2f x %.2f in)", w, height))
  invisible(path)
}

# Readable label colour for a filled tile: take whichever of white and the
# primary ink has the higher WCAG contrast against the fill. The two are equal
# where the fill's relative luminance L solves 1.05/(L+0.05) = (L+0.05)/(Li+0.05)
# for the ink luminance Li, i.e. L = sqrt(1.05*(Li+0.05)) - 0.05 -- about 0.20
# against #1A1A1A, so the flip happens well down the ramp. A fixed 0.42 cutoff
# was wrong for any ramp whose midtones are mid-lightness: it put white on
# #A3A1CB at 2.5:1 where near-black would have had 7:1.
rel_luminance <- function(rgb01) {
  lin <- ifelse(rgb01 <= 0.03928, rgb01 / 12.92, ((rgb01 + 0.055) / 1.055)^2.4)
  as.vector(lin %*% c(0.2126, 0.7152, 0.0722))
}

label_ink_for_fill <- function(values, colours, limits = c(0, 1)) {
  ramp <- grDevices::colorRamp(colours)
  frac <- (values - limits[1]) / diff(limits)
  frac[is.na(frac)] <- 0
  lum  <- rel_luminance(ramp(pmin(pmax(frac, 0), 1)) / 255)
  ink_lum  <- rel_luminance(t(grDevices::col2rgb(INK[["primary"]])) / 255)
  crossover <- sqrt(1.05 * (ink_lum + 0.05)) - 0.05
  ifelse(lum < crossover, "#FFFFFF", INK[["primary"]])
}
