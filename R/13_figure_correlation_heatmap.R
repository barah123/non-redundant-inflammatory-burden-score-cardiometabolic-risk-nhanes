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

m <- cormat[ord, ord]
d <- as.data.frame(as.table(m))
names(d) <- c("row", "col", "r")

# Every value here is positive (0.11-0.53); a -1/+1 diverging scale would
# waste its negative half and visually imply a sign range that never occurs.
# Keep only the strictly lower triangle: the matrix is symmetric, so the
# upper triangle is a redundant mirror, and the diagonal is always 1.00 and
# carries no information once the row/column labels already identify each
# variable.
row_idx <- match(as.character(d$row), ord)
col_idx <- match(as.character(d$col), ord)
d <- d[row_idx > col_idx, ]
# Rows never include the first variable (hsCRP has nothing above it to pair
# with as a row); columns never include the last variable (Plt has nothing
# below it to pair with as a column). Building each factor's levels from
# exactly the subset that occurs, in the right order, avoids both an empty
# axis category and the named-vector-as-limits bug that previously made
# ggplot fall back to the raw, un-formatted variable names.
d$row <- factor(LAB[as.character(d$row)], levels = rev(unname(LAB[ord[-1]])))
d$col <- factor(LAB[as.character(d$col)], levels = unname(LAB[ord[-length(ord)]]))
d$txt_col <- ifelse(d$r > 0.4, SURFACE, INK_PRIMARY)

p <- ggplot(d, aes(x = col, y = row, fill = r)) +
  geom_tile(colour = SURFACE, linewidth = GAP_SURFACE) +
  geom_text(aes(label = sprintf("%.2f", r), colour = txt_col),
            size = PT_ANNOT / .pt, family = FONT_FAMILY) +
  scale_colour_identity() +
  scale_fill_gradient(low = SEQ_LOW, high = SEQ_HIGH, limits = c(0, 1),
                       name = "Survey-weighted\nPearson r\n(log-transformed)") +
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
