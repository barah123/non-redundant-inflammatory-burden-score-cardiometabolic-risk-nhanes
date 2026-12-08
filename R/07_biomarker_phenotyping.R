# Survey-weighted dimensionality reduction of the inflammatory biomarker panel
# (Stage 9 / Work Package 3: "weighted PCA as the primary dimensionality
# reduction approach, clustering as an exploratory extension"). This replaces
# the unweighted sklearn PCA used only as a quick feasibility probe earlier --
# the covariance structure here is estimated under the actual NHANES design
# via survey::svyvar(), then eigen-decomposed on the implied correlation scale.

source(here::here("nhanes_inflammation_project", "R", "00_config.R"))
suppressPackageStartupMessages(library(survey))

pooled <- arrow::read_parquet(file.path(PROCESSED_DIR, "analytic_sample.parquet")) %>%
  mutate(log_nlr = log(NLR), log_sii = log(SII))

design <- svydesign(
  ids = ~cycle_psu, strata = ~cycle_strata, weights = ~pooled_weight,
  data = pooled, nest = TRUE
)

vars <- c("log_hscrp", "LBXWBCSI", "log_nlr", "PLR", "MLR", "log_sii")
covmat_raw <- as.matrix(svyvar(reformulate(vars), design, na.rm = TRUE))
covmat <- matrix(as.vector(covmat_raw), nrow = length(vars), ncol = length(vars),
                  dimnames = list(vars, vars))
cormat <- cov2cor(covmat)

cat("=== Survey-weighted correlation matrix (inflammatory biomarkers) ===\n")
print(round(cormat, 2))

eig <- eigen(cormat, symmetric = TRUE)
var_explained <- eig$values / sum(eig$values)

cat("\n=== Survey-weighted PCA (eigen-decomposition of weighted correlation matrix) ===\n")
cat("Eigenvalues:", round(eig$values, 3), "\n")
cat("Variance explained:", round(var_explained, 3), "\n")
cat("Components with eigenvalue > 1 (Kaiser criterion):", sum(eig$values > 1), "\n")

loadings <- eig$vectors
rownames(loadings) <- vars
colnames(loadings) <- paste0("PC", seq_len(ncol(loadings)))
cat("\nLoadings (first 3 components):\n")
print(round(loadings[, 1:3], 2))

dir.create(here::here("nhanes_inflammation_project", "results"), showWarnings = FALSE)
saveRDS(list(cormat = cormat, eigen = eig, var_explained = var_explained),
        here::here("nhanes_inflammation_project", "results", "weighted_pca.rds"))
cat("\nSaved -> nhanes_inflammation_project/results/weighted_pca.rds\n")
