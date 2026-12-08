# Revision fix for M2 (reviewer): the original 6-marker PCA (log hsCRP, WBC,
# log NLR, PLR, MLR, log SII) built in mathematical coupling. NLR/PLR/MLR all
# share lymphocytes in the denominator, and SII = platelets*neutrophils/
# lymphocytes is a near-deterministic function of components already in NLR
# and PLR. The apparent "leukocyte/platelet-ratio axis" partly reflects that
# construction, not independent biology.
#
# Fix: redo the weighted PCA on the raw, less-coupled inputs -- log hsCRP and
# the four absolute CBC components (neutrophils, lymphocytes, monocytes,
# platelets) plus total WBC -- and separately on a reduced, non-overlapping
# ratio set (hsCRP, NLR, PLR, MLR; drop SII and WBC) as a robustness check.
# Also adds parallel analysis alongside the Kaiser criterion (reviewer m-item),
# and triangulates the cluster solution across covariance structures and
# algorithms (M1): full Mclust, spherical-only Mclust, k-means, and bootstrap
# ARI across G = 2, 3, 4.

source(here::here("nhanes_inflammation_project", "R", "00_config.R"))
suppressPackageStartupMessages({
  library(survey)
  library(mclust)
  library(psych)
})

pooled_full <- arrow::read_parquet(file.path(PROCESSED_DIR, "analytic_sample.parquet"))
n_excluded <- sum(pooled_full$LBXWBCSI > 20)
cat("Excluding", n_excluded, "/", nrow(pooled_full), "participants with WBC > 20 (as in the original analysis)\n")
pooled <- pooled_full %>% filter(LBXWBCSI <= 20)

design <- svydesign(ids = ~cycle_psu, strata = ~cycle_strata,
                     weights = ~pooled_weight, data = pooled, nest = TRUE)

weighted_pca <- function(vars, design) {
  wmean <- as.numeric(svymean(reformulate(vars), design, na.rm = TRUE))[seq_along(vars)]
  covmat_raw <- as.matrix(svyvar(reformulate(vars), design, na.rm = TRUE))
  covmat <- matrix(as.vector(covmat_raw), nrow = length(vars), ncol = length(vars),
                    dimnames = list(vars, vars))
  wsd <- sqrt(diag(covmat))
  names(wmean) <- names(wsd) <- vars
  cormat <- cov2cor(covmat)
  eig <- eigen(cormat, symmetric = TRUE)
  list(wmean = wmean, wsd = wsd, cormat = cormat, eig = eig)
}

cat("\n=== MODEL A: raw CBC components + hsCRP (6 vars, fixes ratio coupling) ===\n")
pooled <- pooled %>% mutate(
  log_hscrp = log(pmax(LBXHSCRP_bridged, 0.01)),
  log_wbc = log(LBXWBCSI), log_neut = log(pmax(LBDNENO, 0.01)),
  log_lymph = log(pmax(LBDLYMNO, 0.01)), log_mono = log(pmax(LBDMONO, 0.01)),
  log_plt = log(LBXPLTSI)
)
design <- svydesign(ids = ~cycle_psu, strata = ~cycle_strata,
                     weights = ~pooled_weight, data = pooled, nest = TRUE)
vars_A <- c("log_hscrp", "log_wbc", "log_neut", "log_lymph", "log_mono", "log_plt")
pcaA <- weighted_pca(vars_A, design)
cat("Correlation matrix:\n"); print(round(pcaA$cormat, 2))
cat("\nEigenvalues:", round(pcaA$eig$values, 3), "\n")
cat("Variance explained:", round(pcaA$eig$values / sum(pcaA$eig$values), 3), "\n")
cat("Components with eigenvalue > 1:", sum(pcaA$eig$values > 1), "\n")
loadA <- pcaA$eig$vectors; rownames(loadA) <- vars_A; colnames(loadA) <- paste0("PC", 1:6)
cat("Loadings (first 3 PCs):\n"); print(round(loadA[, 1:3], 2))

cat("\n--- Parallel analysis (unweighted approximation on weighted-standardized data) ---\n")
ZA <- scale(as.matrix(pooled[, vars_A]), center = pcaA$wmean, scale = pcaA$wsd)
set.seed(20261207)
pa_A <- fa.parallel(ZA, fa = "pc", n.iter = 50, plot = FALSE)
cat("Parallel analysis suggests", pa_A$ncomp, "components to retain (vs. Kaiser:", sum(pcaA$eig$values > 1), ")\n")

cat("\n\n=== MODEL B: reduced non-overlapping ratio set (hsCRP, NLR, PLR, MLR only; drop SII, WBC) ===\n")
pooled <- pooled %>% mutate(log_nlr = log(NLR), log_mlr = log(MLR))
design <- svydesign(ids = ~cycle_psu, strata = ~cycle_strata,
                     weights = ~pooled_weight, data = pooled, nest = TRUE)
vars_B <- c("log_hscrp", "log_nlr", "PLR", "log_mlr")
pcaB <- weighted_pca(vars_B, design)
cat("Correlation matrix:\n"); print(round(pcaB$cormat, 2))
cat("\nEigenvalues:", round(pcaB$eig$values, 3), "\n")
cat("Variance explained:", round(pcaB$eig$values / sum(pcaB$eig$values), 3), "\n")
cat("Components with eigenvalue > 1:", sum(pcaB$eig$values > 1), "\n")

cat("\n\n=== Clustering robustness on MODEL A's retained PC scores ===\n")
n_pc_A <- max(2, sum(pcaA$eig$values > 1))  # at least 2 for a 2D plane; report both criteria
cat("Using", n_pc_A, "PCs (Kaiser criterion) for clustering\n")
scoresA <- ZA %*% pcaA$eig$vectors[, seq_len(n_pc_A)]
colnames(scoresA) <- paste0("PC", seq_len(n_pc_A))

set.seed(20261207)
mc_all <- Mclust(scoresA, G = 2:6)
cat("Full Mclust (all covariance structures) selected G =", mc_all$G,
    "model =", mc_all$modelName, "\n")
print(round(mc_all$BIC, 1))

mc_sph <- Mclust(scoresA, G = 2:6, modelNames = c("EII", "VII"))
cat("Spherical-only Mclust selected G =", mc_sph$G, "model =", mc_sph$modelName, "\n")

km4 <- kmeans(scoresA, centers = 4, nstart = 50)
cat("ARI, full-Mclust vs k-means(4):", round(adjustedRandIndex(mc_all$classification, km4$cluster), 3), "\n")
cat("ARI, full-Mclust vs spherical-Mclust:", round(adjustedRandIndex(mc_all$classification, mc_sph$classification), 3), "\n")

cat("\n--- Bootstrap ARI across candidate G (50 reps each; compares to a fixed-G fit on the full sample) ---\n")
boot_ari <- function(sc, G, B = 50) {
  base <- Mclust(sc, G = G, verbose = FALSE)$classification
  out <- numeric(B)
  for (b in seq_len(B)) {
    i <- sample(nrow(sc), replace = TRUE)
    m <- tryCatch(Mclust(sc[i, ], G = G, verbose = FALSE), error = function(e) NULL)
    out[b] <- if (is.null(m)) NA else adjustedRandIndex(base[i], m$classification)
  }
  out
}
ari2 <- boot_ari(scoresA, 2); ari3 <- boot_ari(scoresA, 3); ari4 <- boot_ari(scoresA, 4)
cat("Mean ARI by G -> G=2:", round(mean(ari2, na.rm=TRUE), 3),
    " G=3:", round(mean(ari3, na.rm=TRUE), 3),
    " G=4:", round(mean(ari4, na.rm=TRUE), 3), "\n")

dir.create(here::here("nhanes_inflammation_project", "results"), showWarnings = FALSE)
saveRDS(list(pcaA = pcaA, pcaB = pcaB, pa_A = pa_A, scoresA = scoresA,
             mc_all = mc_all, mc_sph = mc_sph, km4 = km4,
             ari_boot = list(G2 = ari2, G3 = ari3, G4 = ari4),
             pooled_excluded_n = n_excluded),
        here::here("nhanes_inflammation_project", "results", "revision_pca_raw.rds"))
cat("\nSaved -> nhanes_inflammation_project/results/revision_pca_raw.rds\n")
