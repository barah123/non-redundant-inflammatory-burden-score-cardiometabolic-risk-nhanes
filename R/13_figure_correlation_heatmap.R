# =============================================================================
# 13_figure_correlation_heatmap.R
# Figure 2: survey-weighted correlation structure among hsCRP and the four
# absolute differential counts (neutrophils, lymphocytes, monocytes,
# platelets). Total white blood cell count is excluded from this set because
# it is approximately the sum of the differential counts and would
# reintroduce shared-component overlap one level removed from the ratio
# indices (see 25_revision_pca_no_wbc.R). This is the figure underlying the
# "Inflammatory biomarker structure" Results section: a single dominant
# axis, not two independent ones.
#
# Pooled, survey-weighted (PSU+strata+weight) correlation matrix; n = 16,307
# (excludes the 12 WBC>20 leukocytosis outliers, consistent with the PCA).
# =============================================================================

source(here::here("nhanes_inflammation_project", "R", "12_theme_publication.R"))

pca_result <- readRDS(here::here("nhanes_inflammation_project", "results", "revision_pca_nowbc.rds"))
cormat <- pca_result$cormat

LAB <- c(log_hscrp = "log(hsCRP)", log_neut = "log(Neut)",
         log_lymph = "log(Lymph)", log_mono = "log(Mono)", log_plt = "log(Plt)")
ord <- c("log_hscrp", "log_neut", "log_lymph", "log_mono", "log_plt")

d <- as.data.frame(as.table(cormat[ord, ord]))
names(d) <- c("row", "col", "r")
d$row <- factor(LAB[as.character(d$row)], levels = LAB[ord])
d$col <- factor(LAB[as.character(d$col)], levels = rev(LAB[ord]))
d$txt_col <- ifelse(abs(d$r) > 0.55, SURFACE, INK_PRIMARY)

p <- ggplot(d, aes(x = row, y = col, fill = r)) +
  geom_tile(colour = SURFACE, linewidth = GAP_SURFACE) +
  geom_text(aes(label = sprintf("%.2f", r), colour = txt_col),
            size = PT_ANNOT / .pt, family = FONT_FAMILY) +
  scale_colour_identity() +
  scale_fill_gradient2(low = DIV_LOW, mid = DIV_MID, high = DIV_HIGH,
                        midpoint = 0, limits = c(-1, 1),
                        name = "Survey-weighted\nPearson r\n(log scale)") +
  coord_fixed() +
  labs(x = NULL, y = NULL) +
  theme_pub(grid = "none") +
  theme(
    axis.line = element_blank(),
    axis.ticks = element_blank(),
    axis.text.x = element_text(angle = 40, hjust = 1),
    legend.position = "right"
  )

save_pub(p, stem = "Figure_biomarker_correlation", width_mm = MM_1COL, height_mm = 75)
cat("Figure 2 (biomarker correlation heatmap, hsCRP + 4 differential counts, no WBC) done.\n")
