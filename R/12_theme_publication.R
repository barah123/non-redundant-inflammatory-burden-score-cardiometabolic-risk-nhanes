# =============================================================================
# 12_theme_publication.R
# Shared figure specification for the NHANES dietary-inflammation manuscript.
# EVERY figure script sources this file. Change a constant here once, not in
# an individual figure script.
#
# Adapted from the house style in
# LCS_2timepoint_analysis_COS5AUG26/figures_publication/scripts/00_theme_publication.R
# (same canvas/type/ink/mark/export infrastructure; the categorical identity
# palette below is new, since this manuscript's identity variable is 4
# inflammatory phenotypes, not a 2- or 3-way visit/direction contrast).
#
# Target: Frontiers in Nutrition (candidate journal, see CLAUDE.md) -- reuses
# the same canvas widths/line-weight floor as the sibling manuscript; adjust
# here if the submission journal differs.
# =============================================================================

suppressPackageStartupMessages({
  library(ggplot2)
  library(grid)
})

# ---- 1. Canvas -------------------------------------------------------------
MM_1COL   <- 85     # single column   -> 1004 px @ 300 dpi
MM_2COL   <- 180    # full width      -> 2126 px @ 300 dpi
MM_MAXH   <- 230    # working ceiling, leaves room for the caption
DPI_RASTER <- 600
MM2IN <- function(mm) mm / 25.4

# ---- 2. Type ---------------------------------------------------------------
FONT_FAMILY <- "Helvetica"
PT_PANEL_LABEL <- 11
PT_AXIS_TITLE  <- 9
PT_AXIS_TEXT   <- 8
PT_LEGEND_T    <- 8.5
PT_LEGEND_TEXT <- 8
PT_ANNOT       <- 8    # Frontiers floor -- never go lower
PT_STRIP       <- 8.5

# ---- 3. Ink ----------------------------------------------------------------
INK_PRIMARY   <- "#1A1A1A"
INK_SECONDARY <- "#4D4D4D"
INK_MUTED     <- "#767676"
INK_GRID      <- "#E4E4E4"
INK_AXIS      <- "#595959"
SURFACE       <- "#FFFFFF"
INK_LEADER    <- "#B0B0B0"

# ---- 4. Colour -------------------------------------------------------------
# Phenotype identity (4 data-driven inflammatory clusters from
# 08_phenotype_clustering.R). Okabe-Ito derived; checked with the dataviz
# skill's validate_palette.js (light mode):
#   lightness band PASS, chroma floor PASS,
#   CVD separation PASS (worst adjacent deltaE 11.0 deutan / 8.6 tritan),
#   normal-vision floor PASS (worst adjacent deltaE 16.4),
#   contrast-vs-surface WARN for #CC79A7 only (2.98:1) -- mitigated throughout
#   by a SURFACE ring on marks (see RING_MARK) and by every figure carrying a
#   visible legend / direct label, never colour alone.
# Order is fixed identity, not severity: assigned by cluster number, reused
# identically across every figure in this manuscript.
PHENO_COL <- c(
  "1" = "#CC79A7",  # small, high leukocyte-ratio ("multidimensional elevated")
  "2" = "#009E73",  # moderate hsCRP-elevated
  "3" = "#0072B2",  # largest, lowest inflammatory burden (reference group)
  "4" = "#D55E00"   # hsCRP + WBC elevated
)
PHENO_LABELS <- c(
  "1" = "Phenotype 1: High leukocyte-ratio (3.0%)",
  "2" = "Phenotype 2: CRP-elevated (22.8%)",
  "3" = "Phenotype 3: Low burden (55.6%, reference)",
  "4" = "Phenotype 4: CRP+WBC-elevated (18.6%)"
)

# Secondary, exploratory 2-group split (25_revision_pca_no_wbc.R), fit on the
# no-WBC PCA (hsCRP + 4 differential counts). The two groups separate on PC2
# (the weak secondary axis), NOT on PC1 (the inflammatory-burden axis), so the
# labels below deliberately do NOT say "higher/lower burden" -- that claim
# belongs to PC1 and would misrepresent what this split actually captures.
# Group 2 = larger (reference); Group 1 = smaller. Reuses two already-
# validated hues from the 4-way palette above rather than inventing new ones.
PHENO2_COL <- c("1" = "#D55E00", "2" = "#0072B2")
PHENO2_LABELS <- c(
  "1" = "Group 1, exploratory (7.8%)",
  "2" = "Group 2, exploratory (92.2%, reference)"
)

# Diverging, for signed magnitude (correlation matrices). Two hues, neutral
# grey midpoint -- never a hue at the midpoint.
DIV_LOW     <- "#2166AC"
DIV_MID     <- "#F7F7F7"
DIV_HIGH    <- "#B2182B"

# Sequential, for unsigned magnitude.
SEQ_LOW     <- "#F2F6FA"
SEQ_HIGH    <- "#0B3D66"

# Single-series identity (dose-response curve): reuse the theme's own blue.
COL_SINGLE  <- "#0072B2"

# ---- 5. Marks --------------------------------------------------------------
PT_2PT_MM     <- 0.7056 # 2 pt in mm -- Frontiers line-weight floor
PT_SIZE       <- 1.6
PT_SIZE_LARGE <- 2.8
LINE_MAIN     <- PT_2PT_MM
LINE_REF      <- PT_2PT_MM
LINE_AXIS     <- PT_2PT_MM
GAP_SURFACE   <- 0.25   # mm -- surface gap/ring, NOT a drawn line
RING_MARK     <- GAP_SURFACE * 2

# ---- 6. Theme ---------------------------------------------------------------
theme_pub <- function(base_size = PT_AXIS_TEXT, grid = c("none", "y", "both")) {
  grid <- match.arg(grid)
  th <- theme_classic(base_size = base_size, base_family = FONT_FAMILY) +
    theme(
      text             = element_text(family = FONT_FAMILY, colour = INK_PRIMARY),
      axis.title       = element_text(size = PT_AXIS_TITLE, colour = INK_PRIMARY),
      axis.text        = element_text(size = PT_AXIS_TEXT,  colour = INK_SECONDARY),
      axis.line        = element_line(colour = INK_AXIS, linewidth = LINE_AXIS),
      axis.ticks       = element_line(colour = INK_AXIS, linewidth = LINE_AXIS),
      axis.ticks.length = unit(1.4, "pt"),
      legend.title     = element_text(size = PT_LEGEND_T, colour = INK_PRIMARY),
      legend.text      = element_text(size = PT_LEGEND_TEXT, colour = INK_SECONDARY),
      legend.key.size  = unit(3.2, "mm"),
      legend.background = element_blank(),
      legend.key       = element_blank(),
      legend.margin    = margin(0, 0, 0, 0),
      strip.background = element_blank(),
      strip.text       = element_text(size = PT_STRIP, colour = INK_PRIMARY, face = "bold"),
      plot.title       = element_blank(),
      plot.subtitle    = element_blank(),
      plot.background  = element_rect(fill = SURFACE, colour = NA),
      panel.background = element_rect(fill = SURFACE, colour = NA),
      plot.margin      = margin(2, 2, 2, 2, "mm")
    )
  if (grid == "y")    th <- th + theme(panel.grid.major.y = element_line(colour = INK_GRID, linewidth = 0.25))
  if (grid == "both") th <- th + theme(panel.grid.major = element_line(colour = INK_GRID, linewidth = 0.25))
  th
}

tag_pub <- function() {
  theme(plot.tag = element_text(size = PT_PANEL_LABEL, face = "bold",
                                family = FONT_FAMILY, colour = INK_PRIMARY,
                                hjust = 0, vjust = 1),
        plot.tag.position = "topleft",
        plot.margin = margin(5, 2, 2, 2, "mm"))
}
PANEL_TAGS <- c("(A)", "(B)", "(C)", "(D)", "(E)", "(F)")

# ---- 7. Export --------------------------------------------------------------
pdf_device <- local({
  chosen <- NULL
  function() {
    if (!is.null(chosen)) return(chosen)
    ok <- isTRUE(tryCatch({
      tf <- tempfile(fileext = ".pdf")
      suppressWarnings(cairo_pdf(tf, width = 1, height = 1))
      try(dev.off(), silent = TRUE)
      good <- file.exists(tf) && file.info(tf)$size > 0
      unlink(tf)
      good
    }, error = function(e) FALSE))
    if (!ok) message("  note: cairo unavailable - PDF written with base pdf() device")
    chosen <<- if (ok) cairo_pdf else "pdf"
    chosen
  }
})

save_pub <- function(plot, stem, width_mm, height_mm, dpi = DPI_RASTER,
                     outdir = here::here("nhanes_inflammation_project", "figures")) {
  dir.create(outdir, showWarnings = FALSE, recursive = TRUE)
  w <- MM2IN(width_mm); h <- MM2IN(height_mm)
  stopifnot(height_mm <= MM_MAXH)

  ggsave(file.path(outdir, paste0(stem, ".tiff")), plot, width = w, height = h,
         dpi = dpi, units = "in", compression = "lzw", bg = SURFACE, device = "tiff")
  ggsave(file.path(outdir, paste0(stem, ".pdf")), plot, width = w, height = h,
         units = "in", bg = SURFACE, device = pdf_device())
  ggsave(file.path(outdir, paste0(stem, ".png")), plot, width = w, height = h,
         dpi = dpi, units = "in", bg = SURFACE, device = "png")

  cat(sprintf("  saved %-34s %5.1f x %5.1f mm  @%d dpi  (%d x %d px)\n",
              stem, width_mm, height_mm, dpi,
              round(w * dpi), round(h * dpi)))
  invisible(NULL)
}

cat("Publication theme loaded:", FONT_FAMILY,
    "| Frontiers widths", MM_1COL, "or", MM_2COL, "mm |",
    DPI_RASTER, "dpi | type floor", PT_ANNOT, "pt | line floor 2 pt\n")
