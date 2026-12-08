# Fast companion to 19_revision_pca_raw.R: recomputes the corrected (raw
# CBC-components) weighted PCA and a single Mclust fit (no bootstrap), and
# exports a SEQN-indexed table of PC scores and the corrected phenotype label
# for use in the incremental-value and BMI-sensitivity scripts. Kept separate
# from 19_revision_pca_raw.R so it does not have to wait on that script's
# 150-fit bootstrap to produce something downstream scripts can join on.

source(here::here("nhanes_inflammation_project", "R", "00_config.R"))
suppressPackageStartupMessages({
  library(survey)
  library(mclust)
})

pooled_full <- arrow::read_parquet(file.path(PROCESSED_DIR, "analytic_sample.parquet"))
n_excluded <- sum(pooled_full$LBXWBCSI > 20)
pooled <- pooled_full %>%
  filter(LBXWBCSI <= 20) %>%
  mutate(
    log_hscrp = log(pmax(LBXHSCRP_bridged, 0.01)),
    log_wbc = log(LBXWBCSI), log_neut = log(pmax(LBDNENO, 0.01)),
    log_lymph = log(pmax(LBDLYMNO, 0.01)), log_mono = log(pmax(LBDMONO, 0.01)),
    log_plt = log(LBXPLTSI)
  )

design <- svydesign(ids = ~cycle_psu, strata = ~cycle_strata,
                     weights = ~pooled_weight, data = pooled, nest = TRUE)

vars_A <- c("log_hscrp", "log_wbc", "log_neut", "log_lymph", "log_mono", "log_plt")
wmean <- as.numeric(svymean(reformulate(vars_A), design, na.rm = TRUE))[seq_along(vars_A)]
covmat_raw <- as.matrix(svyvar(reformulate(vars_A), design, na.rm = TRUE))
covmat <- matrix(as.vector(covmat_raw), nrow = length(vars_A), ncol = length(vars_A),
                  dimnames = list(vars_A, vars_A))
wsd <- sqrt(diag(covmat)); names(wmean) <- names(wsd) <- vars_A
cormat <- cov2cor(covmat)
eig <- eigen(cormat, symmetric = TRUE)

cat("Eigenvalues (corrected, raw-count model):", round(eig$values, 3), "\n")
cat("Components with eigenvalue > 1:", sum(eig$values > 1), "\n")

Z <- scale(as.matrix(pooled[, vars_A]), center = wmean, scale = wsd)
n_pc <- max(2, sum(eig$values > 1))
scores <- Z %*% eig$vectors[, seq_len(n_pc)]
colnames(scores) <- paste0("PC", seq_len(n_pc))

set.seed(20261207)
mc <- Mclust(scores, G = 2:6)
cat("Full Mclust selected G =", mc$G, "model =", mc$modelName, "\n")
cat("Cluster sizes:\n"); print(table(mc$classification))

out <- pooled %>%
  select(SEQN, cycle) %>%
  bind_cols(as.data.frame(scores)) %>%
  mutate(phenotype_corrected = factor(mc$classification))

arrow::write_parquet(out, file.path(PROCESSED_DIR, "revision_phenotype_scores.parquet"))
saveRDS(list(eig = eig, wmean = wmean, wsd = wsd, mc = mc, n_pc = n_pc, cormat = cormat),
        here::here("nhanes_inflammation_project", "results", "revision_pca_raw_fast.rds"))
cat("\nSaved -> data_processed/revision_phenotype_scores.parquet (n=", nrow(out), ")\n")
cat("Saved -> results/revision_pca_raw_fast.rds\n")
