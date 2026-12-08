# Reviewer point: total WBC is approximately the sum of the differential
# counts (neutrophils + lymphocytes + monocytes + a small basophil/eosinophil
# share), so including WBC alongside the differentials in the PCA reintroduces
# the same kind of overlap the original ratio-based PCA had. This script:
#   (a) redoes the weighted PCA on hsCRP + the 4 differential counts only
#       (neutrophils, lymphocytes, monocytes, platelets; no WBC);
#   (b) orients PC1 so higher = higher inflammatory burden (reviewer's sign
#       request), instead of higher = lower burden;
#   (c) re-fits the Gaussian mixture clustering on this PC1 (plus a second,
#       much weaker axis for a 2-D fit, as before);
#   (d) builds the head-to-head incremental-value comparison the reviewer
#       asked for: hsCRP alone vs hsCRP+NLR vs hsCRP+SII vs hsCRP+WBC vs
#       hsCRP+PC1, for all 8 outcomes, BMI-adjusted, same Wald/pseudo-R2
#       framework as before.

source(here::here("nhanes_inflammation_project", "R", "00_config.R"))
suppressPackageStartupMessages({
  library(survey)
  library(mclust)
  library(broom)
})

pooled_full <- arrow::read_parquet(file.path(PROCESSED_DIR, "analytic_sample.parquet"))
n_excluded <- sum(pooled_full$LBXWBCSI > 20)
pooled <- pooled_full %>%
  filter(LBXWBCSI <= 20) %>%
  mutate(
    log_hscrp = log(pmax(LBXHSCRP_bridged, 0.01)),
    log_neut = log(pmax(LBDNENO, 0.01)), log_lymph = log(pmax(LBDLYMNO, 0.01)),
    log_mono = log(pmax(LBDMONO, 0.01)), log_plt = log(LBXPLTSI),
    log_nlr = log(NLR), log_sii = log(SII),
    RIAGENDR = factor(RIAGENDR, labels = c("Male", "Female")),
    RIDRETH = factor(RIDRETH), SMQ020 = factor(SMQ020), cycle = factor(cycle)
  )

design <- svydesign(ids = ~cycle_psu, strata = ~cycle_strata,
                     weights = ~pooled_weight, data = pooled, nest = TRUE)

vars_nowbc <- c("log_hscrp", "log_neut", "log_lymph", "log_mono", "log_plt")
wmean <- as.numeric(svymean(reformulate(vars_nowbc), design, na.rm = TRUE))[seq_along(vars_nowbc)]
covmat_raw <- as.matrix(svyvar(reformulate(vars_nowbc), design, na.rm = TRUE))
covmat <- matrix(as.vector(covmat_raw), nrow = length(vars_nowbc), ncol = length(vars_nowbc),
                  dimnames = list(vars_nowbc, vars_nowbc))
wsd <- sqrt(diag(covmat)); names(wmean) <- names(wsd) <- vars_nowbc
cormat <- cov2cor(covmat)
eig <- eigen(cormat, symmetric = TRUE)

cat("=== PCA without WBC: hsCRP + 4 differential counts only ===\n")
cat("Correlation matrix:\n"); print(round(cormat, 2))
cat("Eigenvalues:", round(eig$values, 3), "\n")
cat("Variance explained:", round(eig$values / sum(eig$values), 3), "\n")
cat("Components with eigenvalue > 1:", sum(eig$values > 1), "\n")
load1 <- eig$vectors[, 1]; names(load1) <- vars_nowbc
cat("PC1 loadings (before sign orientation):\n"); print(round(load1, 2))

# Orient PC1 so higher = higher burden (all inputs load positively once we
# flip, since the unoriented loadings here are already uniformly signed).
flip <- sign(mean(load1))
eig$vectors[, 1] <- eig$vectors[, 1] * flip
cat("Sign flip applied (", if (flip < 0) "yes" else "no, already oriented correctly", "): higher PC1 now = higher burden\n")

Z <- scale(as.matrix(pooled[, vars_nowbc]), center = wmean, scale = wsd)
n_pc <- max(2, sum(eig$values > 1))
scores <- Z %*% eig$vectors[, seq_len(n_pc)]
colnames(scores) <- paste0("PC", seq_len(n_pc))
pooled <- bind_cols(pooled, as.data.frame(scores))
design <- svydesign(ids = ~cycle_psu, strata = ~cycle_strata,
                     weights = ~pooled_weight, data = pooled, nest = TRUE)

cat("\n=== Clustering robustness on the no-WBC PCA ===\n")
set.seed(20261207)
mc_all <- Mclust(scores, G = 2:6)
cat("Full Mclust selected G =", mc_all$G, "model =", mc_all$modelName, "\n")
pooled$phenotype_nowbc <- factor(mc_all$classification)
cat("Cluster sizes:\n"); print(table(pooled$phenotype_nowbc))

cat("\n=== Head-to-head incremental value: PC1 (no WBC) vs NLR vs SII vs WBC, beyond hsCRP ===\n")
base_covars <- "RIDAGEYR + RIAGENDR + RIDRETH + INDFMPIR + SMQ020 + PA_active + cycle + BMXBMI"
outcome_var <- c(HbA1c = "LBXGH", FastingGlu = "LBXGLU", HDL = "LBDHDD",
                  Triglycerides = "LBXTR", SBP = "sbp_mean", DBP = "dbp_mean",
                  BMI = "BMXBMI", Waist = "BMXWAIST")
is_fasting <- c(FALSE, TRUE, FALSE, TRUE, FALSE, FALSE, FALSE, FALSE)
names(is_fasting) <- names(outcome_var)
is_bmi_outcome <- names(outcome_var) %in% c("BMI", "Waist")
names(is_bmi_outcome) <- names(outcome_var)

fasting <- pooled %>% filter(!is.na(pooled_fasting_weight), pooled_fasting_weight > 0)
design_fast <- svydesign(ids = ~cycle_psu, strata = ~cycle_strata,
                          weights = ~pooled_fasting_weight, data = fasting, nest = TRUE)

wR2 <- function(fit, w, y_name, data) {
  idx <- as.numeric(rownames(model.frame(fit)))
  yy <- data[[y_name]][idx]; w_sub <- w[idx]
  ybar <- weighted.mean(yy, w_sub, na.rm = TRUE)
  1 - sum(w_sub * (yy - fitted(fit))^2, na.rm = TRUE) / sum(w_sub * (yy - ybar)^2, na.rm = TRUE)
}

head_to_head <- function(outcome_label) {
  y <- outcome_var[outcome_label]
  use_fast <- is_fasting[outcome_label]
  d <- if (use_fast) design_fast else design
  dat <- if (use_fast) fasting else pooled
  w <- weights(d)
  cv <- "RIDAGEYR + RIAGENDR + RIDRETH + INDFMPIR + SMQ020 + PA_active + cycle"
  if (!is_bmi_outcome[outcome_label]) cv <- paste(cv, "+ BMXBMI")

  f0 <- svyglm(as.formula(paste(y, "~ log_hscrp +", cv)), design = d)
  f_nlr <- svyglm(as.formula(paste(y, "~ log_hscrp + log_nlr +", cv)), design = d)
  f_sii <- svyglm(as.formula(paste(y, "~ log_hscrp + log_sii +", cv)), design = d)
  f_wbc <- svyglm(as.formula(paste(y, "~ log_hscrp + LBXWBCSI +", cv)), design = d)
  f_pc1 <- svyglm(as.formula(paste(y, "~ log_hscrp + PC1 +", cv)), design = d)

  data.frame(
    outcome = outcome_label, n = nobs(f0),
    R2_hscrp = wR2(f0, w, y, dat),
    R2_hscrp_nlr = wR2(f_nlr, w, y, dat), p_nlr = regTermTest(f_nlr, ~log_nlr)$p,
    R2_hscrp_sii = wR2(f_sii, w, y, dat), p_sii = regTermTest(f_sii, ~log_sii)$p,
    R2_hscrp_wbc = wR2(f_wbc, w, y, dat), p_wbc = regTermTest(f_wbc, ~LBXWBCSI)$p,
    R2_hscrp_pc1 = wR2(f_pc1, w, y, dat), p_pc1 = regTermTest(f_pc1, ~PC1)$p
  )
}

hth <- bind_rows(lapply(names(outcome_var), head_to_head))
hth$dR2_nlr <- hth$R2_hscrp_nlr - hth$R2_hscrp
hth$dR2_sii <- hth$R2_hscrp_sii - hth$R2_hscrp
hth$dR2_wbc <- hth$R2_hscrp_wbc - hth$R2_hscrp
hth$dR2_pc1 <- hth$R2_hscrp_pc1 - hth$R2_hscrp
hth$q_nlr <- p.adjust(hth$p_nlr, method = "BH")
hth$q_sii <- p.adjust(hth$p_sii, method = "BH")
hth$q_wbc <- p.adjust(hth$p_wbc, method = "BH")
hth$q_pc1 <- p.adjust(hth$p_pc1, method = "BH")
print(hth[, c("outcome", "n", "dR2_nlr", "q_nlr", "dR2_sii", "q_sii", "dR2_wbc", "q_wbc", "dR2_pc1", "q_pc1")], digits = 3)

dir.create(here::here("nhanes_inflammation_project", "results", "tables"), recursive = TRUE, showWarnings = FALSE)
write.csv(hth, here::here("nhanes_inflammation_project", "results", "tables", "revision_head_to_head.csv"), row.names = FALSE)

out_scores <- pooled %>% select(SEQN, cycle, PC1, PC2, phenotype_nowbc)
arrow::write_parquet(out_scores, file.path(PROCESSED_DIR, "revision_phenotype_scores_nowbc.parquet"))
saveRDS(list(eig = eig, cormat = cormat, mc_all = mc_all, hth = hth, flip = flip),
        here::here("nhanes_inflammation_project", "results", "revision_pca_nowbc.rds"))
cat("\nSaved -> results/tables/revision_head_to_head.csv, results/revision_pca_nowbc.rds\n")
