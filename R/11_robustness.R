# Work Package 6: robustness and reproducibility.
#  (a) hsCRP > 10 mg/L sensitivity exclusion (acute inflammation) on the
#      primary DII -> log(hsCRP) model.
#  (b) Alternative cluster-count check: is 4 clusters a clear BIC winner,
#      or a close call against 2-6?
#  (c) Complete-case vs. multiple imputation for the primary model, since
#      INDFMPIR (11.2%) and BMXBMI (0.9%) have nontrivial missingness.

source(here::here("nhanes_inflammation_project", "R", "00_config.R"))
suppressPackageStartupMessages({
  library(survey)
  library(broom)
  library(mice)
  library(mclust)
})

pooled <- arrow::read_parquet(file.path(PROCESSED_DIR, "analytic_sample.parquet")) %>%
  mutate(
    RIAGENDR = factor(RIAGENDR, labels = c("Male", "Female")),
    RIDRETH = factor(RIDRETH),
    SMQ020 = factor(SMQ020)
  )

primary_covars <- "scale(DII_ALL) + RIDAGEYR + RIAGENDR + RIDRETH + INDFMPIR + SMQ020 + PA_active + BMXBMI"

cat("=== (a) hsCRP > 10 mg/L sensitivity exclusion ===\n")
design_full <- svydesign(ids = ~cycle_psu, strata = ~cycle_strata,
                          weights = ~pooled_weight, data = pooled, nest = TRUE)
m_full <- svyglm(as.formula(paste("log_hscrp ~", primary_covars)), design = design_full)
tt_full <- tidy(m_full) %>% filter(term == "scale(DII_ALL)")
cat(sprintf("Full sample      (n=%d): beta=%.4f p=%.3g\n", nobs(m_full), tt_full$estimate, tt_full$p.value))

pooled_lowcrp <- pooled %>% filter(LBXHSCRP_bridged <= 10)
design_lowcrp <- svydesign(ids = ~cycle_psu, strata = ~cycle_strata,
                            weights = ~pooled_weight, data = pooled_lowcrp, nest = TRUE)
m_lowcrp <- svyglm(as.formula(paste("log_hscrp ~", primary_covars)), design = design_lowcrp)
tt_lowcrp <- tidy(m_lowcrp) %>% filter(term == "scale(DII_ALL)")
cat(sprintf("hsCRP<=10 only    (n=%d): beta=%.4f p=%.3g\n", nobs(m_lowcrp), tt_lowcrp$estimate, tt_lowcrp$p.value))
cat(sprintf("Excluded %d participants with hsCRP > 10 mg/L (acute-phase response)\n",
            nrow(pooled) - nrow(pooled_lowcrp)))

cat("\n=== (b) Alternative cluster-count check (BIC across G=2:6) ===\n")
clust_saved <- readRDS(here::here("nhanes_inflammation_project", "results", "phenotype_clustering.rds"))
gmm <- clust_saved$gmm
bic_tab <- gmm$BIC
best_per_g <- apply(bic_tab, 1, function(r) max(r, na.rm = TRUE))
cat("Best BIC by number of components (higher = better, mclust convention):\n")
print(round(best_per_g, 1))
cat("Selected G =", gmm$G, "\n")
g_sorted <- sort(best_per_g, decreasing = TRUE)
cat(sprintf("Gap between best (G=%s) and runner-up (G=%s): %.1f BIC units\n",
            names(g_sorted)[1], names(g_sorted)[2], g_sorted[1] - g_sorted[2]))
cat("(Kass & Raftery: >10 BIC units = 'very strong' evidence for the better model)\n")

cat("\n=== (c) Complete-case vs. multiple imputation ===\n")
cat("Complete-case (as used throughout):", sum(complete.cases(pooled[, c("INDFMPIR", "BMXBMI", "SMQ020")])),
    "/", nrow(pooled), "\n")

mice_vars <- c("log_hscrp", "DII_ALL", "RIDAGEYR", "RIAGENDR", "RIDRETH", "INDFMPIR",
                "SMQ020", "PA_active", "BMXBMI", "pooled_weight", "cycle_psu", "cycle_strata")
mice_df <- pooled[, mice_vars]
set.seed(20261207)
imp <- mice(mice_df, m = 5, printFlag = FALSE,
            method = c(log_hscrp = "", DII_ALL = "", RIDAGEYR = "", RIAGENDR = "",
                       RIDRETH = "", INDFMPIR = "pmm", SMQ020 = "logreg",
                       PA_active = "logreg", BMXBMI = "pmm",
                       pooled_weight = "", cycle_psu = "", cycle_strata = ""))

fit_mi <- with(imp, {
  d <- svydesign(ids = ~cycle_psu, strata = ~cycle_strata, weights = ~pooled_weight,
                 data = data.frame(log_hscrp, DII_ALL, RIDAGEYR, RIAGENDR, RIDRETH,
                                    INDFMPIR, SMQ020, PA_active, BMXBMI,
                                    pooled_weight, cycle_psu, cycle_strata),
                 nest = TRUE)
  svyglm(log_hscrp ~ scale(DII_ALL) + RIDAGEYR + RIAGENDR + RIDRETH + INDFMPIR +
           SMQ020 + PA_active + BMXBMI, design = d)
})
pooled_mi <- summary(mice::pool(fit_mi))
dii_row <- pooled_mi[pooled_mi$term == "scale(DII_ALL)", ]
cat(sprintf("Multiple imputation (m=5, n=%d): beta=%.4f p=%.3g\n",
            nrow(pooled), dii_row$estimate, dii_row$p.value))
cat(sprintf("Complete-case comparison      (n=%d): beta=%.4f p=%.3g\n",
            nobs(m_full), tt_full$estimate, tt_full$p.value))

dir.create(here::here("nhanes_inflammation_project", "results"), showWarnings = FALSE)
saveRDS(list(m_full = m_full, m_lowcrp = m_lowcrp, bic_tab = bic_tab, mi_pooled = pooled_mi),
        here::here("nhanes_inflammation_project", "results", "wp6_robustness.rds"))
cat("\nSaved -> nhanes_inflammation_project/results/wp6_robustness.rds\n")
