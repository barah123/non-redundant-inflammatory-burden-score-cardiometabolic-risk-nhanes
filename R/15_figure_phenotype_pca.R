# =============================================================================
# 15_figure_phenotype_pca.R
# S1 Fig (supplementary): the exploratory 2-group split
# (25_revision_pca_no_wbc.R) in the PC1 x PC2 plane of the no-WBC PCA
# (hsCRP + 4 differential counts). PC1 is the single dominant, general
# inflammatory-burden axis; PC2 is a much weaker secondary axis, retained
# only to allow a 2-D fit for the exploratory clustering step. This figure
# is demoted to the supplement because the two groups separate almost
# entirely along the weak PC2 axis, not along PC1, and the split agreed
# poorly with alternative clustering methods on the same scores (adjusted
# Rand index 0 vs k-means) -- see Results/Discussion for why this grouping
# is not treated as a validated phenotype.
#
# n = 16,307 (excludes the 12 WBC>20 leukocytosis outliers kept out of
# clustering). Points are dense, so the cloud is shown at low alpha/small
# size with opaque, surface-ringed centroids carrying the labelled identity.
# =============================================================================

source(here::here("nhanes_inflammation_project", "R", "00_config.R"))
source(here::here("nhanes_inflammation_project", "R", "12_theme_publication.R"))

pooled <- arrow::read_parquet(file.path(PROCESSED_DIR, "revision_phenotype_scores_nowbc.parquet"))
pooled$phenotype_nowbc <- factor(pooled$phenotype_nowbc, levels = names(PHENO2_COL))

centroids <- aggregate(cbind(PC1, PC2) ~ phenotype_nowbc, data = pooled, FUN = mean)
n_tab <- table(pooled$phenotype_nowbc)
centroids$label <- paste0(PHENO2_LABELS[as.character(centroids$phenotype_nowbc)],
                           "\nn=", n_tab[as.character(centroids$phenotype_nowbc)])

PT_CLOUD <- PT_SIZE * 0.22
RING <- GAP_SURFACE * 2.2

# Group 1 (7.8% of the sample) is visually swamped by Group 2's much denser
# cloud at a shared low alpha; give the minority group higher opacity so it
# reads clearly rather than disappearing into the background.
ALPHA_BY_GROUP <- c("1" = 0.45, "2" = 0.18)

p <- ggplot(pooled, aes(x = PC1, y = PC2, colour = phenotype_nowbc)) +
  geom_hline(yintercept = 0, colour = INK_GRID, linewidth = 0.25) +
  geom_vline(xintercept = 0, colour = INK_GRID, linewidth = 0.25) +
  geom_point(aes(alpha = phenotype_nowbc), size = PT_CLOUD, stroke = 0) +
  geom_point(data = centroids, aes(fill = phenotype_nowbc), size = PT_SIZE_LARGE * 1.6,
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
  scale_alpha_manual(values = ALPHA_BY_GROUP, guide = "none") +
  labs(x = "PC1, 41.9% variance (higher = greater inflammatory burden: hsCRP, neutrophils, lymphocytes, monocytes, platelets)",
       y = "PC2, 18.9% variance (secondary axis)") +
  coord_cartesian(xlim = quantile(pooled$PC1, c(.001, .999)),
                   ylim = quantile(pooled$PC2, c(.001, .999))) +
  theme_pub(grid = "none")

save_pub(p, stem = "Figure_S1_phenotype_PCA", width_mm = MM_2COL, height_mm = 110)
cat("S1 Fig (exploratory 2-group PCA scatter, no WBC) done.\n")
