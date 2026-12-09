# =============================================================================
# 14_figure_dose_response.R
# Figure: adjusted dose-response curve, DII -> predicted log(hsCRP), from the
# restricted cubic spline model in 10_nonlinear_interaction.R. The spline-vs-
# linear test found no evidence of nonlinearity (p = 0.95); the figure shows
# the fitted curve with its 95% CI alongside the raw DII distribution so a
# reader can see directly that the (near-linear) fit is not an artifact of a
# thin tail.
# =============================================================================

source(here::here("nhanes_inflammation_project", "R", "00_config.R"))
source(here::here("nhanes_inflammation_project", "R", "12_theme_publication.R"))
suppressPackageStartupMessages({
  library(survey)
  library(patchwork)
})

wp4 <- readRDS(here::here("nhanes_inflammation_project", "results", "wp4_nonlinear_interaction.rds"))
pooled <- arrow::read_parquet(file.path(PROCESSED_DIR, "analytic_sample.parquet"))

dr <- wp4$dose_response
dr$lo <- dr$fit - 1.96 * dr$se
dr$hi <- dr$fit + 1.96 * dr$se

# Rug/histogram panel showing the raw DII distribution across the same x range
rng <- range(dr$DII)
hist_dat <- pooled[pooled$DII_ALL >= rng[1] & pooled$DII_ALL <= rng[2], ]

nonlin_lab <- sprintf(
  "Nonlinearity test (4-df spline\nvs. linear): p = %.2f\nShown over the 1st-99th percentile\nof DII; band widens at these edges,\nwhere data are sparser.",
  wp4$nonlin_p
)

p_main <- ggplot(dr, aes(x = DII, y = fit)) +
  geom_ribbon(aes(ymin = lo, ymax = hi), fill = COL_SINGLE, alpha = 0.18) +
  geom_line(colour = COL_SINGLE, linewidth = LINE_MAIN) +
  annotate("text", x = rng[1], y = max(dr$hi), label = nonlin_lab, hjust = 0,
           vjust = 1, size = (PT_ANNOT - 0.5) / .pt, family = FONT_FAMILY, colour = INK_SECONDARY,
           lineheight = 0.95) +
  scale_x_continuous(limits = rng, expand = expansion(mult = 0.01)) +
  labs(x = NULL, y = "Predicted ln(hsCRP), adjusted") +
  theme_pub(grid = "none") +
  theme(axis.text.x = element_blank(), axis.ticks.x = element_blank(),
        axis.line.x = element_blank(),
        plot.margin = margin(t = 2, r = 4, b = 2, l = 10))

p_hist <- ggplot(hist_dat, aes(x = DII_ALL)) +
  geom_histogram(bins = 40, fill = COL_SINGLE, colour = SURFACE,
                  linewidth = GAP_SURFACE, alpha = 0.55) +
  scale_x_continuous(limits = rng, expand = expansion(mult = 0.01)) +
  labs(x = "Dietary Inflammatory Index (DII) score", y = "Participants (n)") +
  theme_pub(grid = "none") +
  theme(axis.text.y = element_text(size = PT_AXIS_TEXT - 1),
        plot.margin = margin(t = 2, r = 4, b = 2, l = 10))

p <- p_main / p_hist + patchwork::plot_layout(heights = c(3, 1)) +
  patchwork::plot_annotation(tag_levels = "A") &
  theme(plot.tag = element_text(size = PT_PANEL_LABEL, face = "bold", family = FONT_FAMILY))

save_pub(p, stem = "Figure_DII_dose_response", width_mm = MM_1COL, height_mm = 100)
cat("Figure (DII dose-response) done.\n")
