# =============================================================================
# 15_figure_phenotype_pca.R
# Figure 3: the corrected, secondary exploratory 2-group split
# (19b_export_phenotype_scores.R) in the PC1 x PC2 plane of the raw-count
# PCA (19_revision_pca_raw.R). PC1 is the single dominant, general
# inflammatory-burden axis (hsCRP + all 4 CBC differentials + WBC all load
# the same direction). PC2 is a much weaker secondary axis, retained only to
# allow a 2-D fit for the exploratory clustering step -- see Discussion for
# why the group split should be read as secondary to the continuous PC1
# finding (Fig 2 shows the underlying correlation structure).
#
# n = 16,307 (excludes the 12 WBC>20 leukocytosis outliers kept out of
# clustering). Points are dense, so the cloud is shown at low alpha/small
# size with opaque, surface-ringed centroids carrying the labelled identity.
# =============================================================================

source(here::here("nhanes_inflammation_project", "R", "00_config.R"))
source(here::here("nhanes_inflammation_project", "R", "12_theme_publication.R"))

pooled <- arrow::read_parquet(file.path(PROCESSED_DIR, "revision_phenotype_scores.parquet"))
pooled$phenotype_corrected <- factor(pooled$phenotype_corrected, levels = names(PHENO2_COL))

centroids <- aggregate(cbind(PC1, PC2) ~ phenotype_corrected, data = pooled, FUN = mean)
n_tab <- table(pooled$phenotype_corrected)
centroids$label <- paste0(PHENO2_LABELS[as.character(centroids$phenotype_corrected)],
                           "\nn=", n_tab[as.character(centroids$phenotype_corrected)])

PT_CLOUD <- PT_SIZE * 0.22
RING <- GAP_SURFACE * 2.2

p <- ggplot(pooled, aes(x = PC1, y = PC2, colour = phenotype_corrected)) +
  geom_hline(yintercept = 0, colour = INK_GRID, linewidth = 0.25) +
  geom_vline(xintercept = 0, colour = INK_GRID, linewidth = 0.25) +
  geom_point(size = PT_CLOUD, alpha = 0.18, stroke = 0) +
  geom_point(data = centroids, aes(fill = phenotype_corrected), size = PT_SIZE_LARGE * 1.6,
             shape = 21, colour = SURFACE, stroke = RING) +
  ggrepel::geom_text_repel(
    data = centroids, aes(label = label), colour = INK_PRIMARY,
    size = PT_ANNOT / .pt, family = FONT_FAMILY, fontface = "bold",
    bg.colour = SURFACE, bg.r = 0.12, segment.colour = INK_LEADER,
    segment.size = LINE_REF, min.segment.length = 0, box.padding = 0.8,
    seed = 20261207, show.legend = FALSE
  ) +
  scale_colour_manual(values = PHENO2_COL, guide = "none") +
  scale_fill_manual(values = PHENO2_COL, guide = "none") +
  labs(x = "PC1 (dominant inflammatory-burden axis: hsCRP, WBC, neutrophils, lymphocytes, monocytes, platelets)",
       y = "PC2 (weak secondary axis;\nsee Discussion)") +
  coord_cartesian(xlim = quantile(pooled$PC1, c(.001, .999)),
                   ylim = quantile(pooled$PC2, c(.001, .999))) +
  theme_pub(grid = "none")

save_pub(p, stem = "Figure_phenotype_PCA", width_mm = MM_2COL, height_mm = 110)
cat("Figure 3 (corrected 2-group PCA scatter) done.\n")
