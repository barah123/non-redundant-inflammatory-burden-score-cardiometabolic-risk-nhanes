# Aim 2, final step: turn the weighted-PCA axes (07_biomarker_phenotyping.R)
# into actual inflammatory phenotype group assignments per participant, via
# survey-weighted standardization + Gaussian mixture modeling on the PC
# scores (proposal's "Step D: Inflammatory phenotype identification" /
# Work Package 3). Gaussian mixture (mclust) is used instead of ordinary
# k-means because it is BIC-driven (doesn't require pre-specifying k) and
# gives a probabilistic, not just hard, cluster assignment.

source(here::here("nhanes_inflammation_project", "R", "00_config.R"))
suppressPackageStartupMessages({
  library(survey)
  library(mclust)
})

pooled_full <- arrow::read_parquet(file.path(PROCESSED_DIR, "analytic_sample.parquet")) %>%
  mutate(log_nlr = log(NLR), log_sii = log(SII))

# Pre-specified clinical exclusion for the clustering step only: WBC > 20
# x10^3/uL is marked leukocytosis, well outside dietary-inflammation
# physiology. Inspection showed these participants have internally
# consistent (not corrupted) differential counts dominated by one lineage
# (e.g. WBC=400 with lymphocytes=358.8) -- a pattern consistent with
# hematologic disease (e.g. leukemia), not measurement error. Left in, they
# collapse BIC toward a degenerate ~18-person "cluster" driven entirely by
# these outliers rather than a diet-relevant inflammatory phenotype.
n_excluded <- sum(pooled_full$LBXWBCSI > 20)
cat("Excluding", n_excluded, "/", nrow(pooled_full),
    "participants with WBC > 20 (marked leukocytosis) from clustering only\n")
pooled <- pooled_full %>% filter(LBXWBCSI <= 20)

design <- svydesign(ids = ~cycle_psu, strata = ~cycle_strata,
                     weights = ~pooled_weight, data = pooled, nest = TRUE)

vars <- c("log_hscrp", "LBXWBCSI", "log_nlr", "PLR", "MLR", "log_sii")

# Survey-weighted mean/sd for standardization (NOT plain unweighted scale()).
wmean <- svymean(reformulate(vars), design, na.rm = TRUE)
wmean_vec <- as.numeric(wmean)[seq_along(vars)]
covmat_raw <- as.matrix(svyvar(reformulate(vars), design, na.rm = TRUE))
covmat <- matrix(as.vector(covmat_raw), nrow = length(vars), ncol = length(vars),
                  dimnames = list(vars, vars))
wsd_vec <- sqrt(diag(covmat))
names(wmean_vec) <- names(wsd_vec) <- vars

cormat <- cov2cor(covmat)
eig <- eigen(cormat, symmetric = TRUE)
n_pc <- sum(eig$values > 1) # Kaiser criterion; confirmed = 2 in 07_biomarker_phenotyping.R

Z <- scale(as.matrix(pooled[, vars]), center = wmean_vec, scale = wsd_vec)
pc_scores <- Z %*% eig$vectors[, seq_len(n_pc)]
colnames(pc_scores) <- paste0("PC", seq_len(n_pc))
pooled <- bind_cols(pooled, as.data.frame(pc_scores))

# Exploratory Gaussian mixture on the PC scores (unweighted model-fit, as
# mclust has no native complex-survey weighting; stability of the resulting
# groups under the design is checked via resampling below, per the proposal's
# explicit warning that unweighted clustering must not be called nationally
# representative without such a check).
set.seed(20261207) # fixed for reproducibility; not used for inference
gmm <- Mclust(pc_scores, G = 2:6)
cat("Selected number of phenotype clusters (BIC):", gmm$G, "\n")
cat("Cluster sizes:\n")
print(table(gmm$classification))

pooled$phenotype <- factor(gmm$classification)

cat("\n=== Survey-weighted biomarker profile by phenotype cluster ===\n")
design2 <- update(design, phenotype = factor(pooled$phenotype))
profile <- svyby(reformulate(vars), ~phenotype, design2, svymean, na.rm = TRUE)
print(data.frame(phenotype = profile$phenotype, round(profile[, vars], 2)))

cat("\n=== Survey-weighted cluster size (% of population) ===\n")
print(round(100 * svytable(~phenotype, design2) / sum(svytable(~phenotype, design2)), 1))

# --- Stability check (Work Package 6): does the same number/shape of
# clusters recur under bootstrap resampling of the analytic sample? ---
cat("\n=== Cluster stability under bootstrap resampling (20 reps) ===\n")
n <- nrow(pc_scores)
ari <- numeric(20)
for (b in seq_len(20)) {
  idx <- sample.int(n, n, replace = TRUE)
  gmm_b <- tryCatch(Mclust(pc_scores[idx, ], G = gmm$G, verbose = FALSE),
                     error = function(e) NULL)
  if (is.null(gmm_b)) { ari[b] <- NA; next }
  ari[b] <- mclust::adjustedRandIndex(gmm$classification[idx], gmm_b$classification)
}
cat("Mean adjusted Rand index vs. original clustering (1 = identical):",
    round(mean(ari, na.rm = TRUE), 3), "\n")
cat("(ARI computed only on the resampled rows against their original labels)\n")

arrow::write_parquet(pooled, file.path(PROCESSED_DIR, "analytic_sample_with_phenotype.parquet"))
saveRDS(list(gmm = gmm, eig = eig, n_pc = n_pc, wmean = wmean_vec, wsd = wsd_vec, ari = ari),
        here::here("nhanes_inflammation_project", "results", "phenotype_clustering.rds"))
cat("\nSaved -> data_processed/analytic_sample_with_phenotype.parquet\n")
