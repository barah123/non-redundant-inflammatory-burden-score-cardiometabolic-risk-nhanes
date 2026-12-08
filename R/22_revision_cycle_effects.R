# Revision fix for M7: cycle was never included as a covariate in the pooled
# Aim 1 model, and the hsCRP bridging was never checked against an unbridged
# sensitivity analysis. This script adds both.

source(here::here("nhanes_inflammation_project", "R", "00_config.R"))
suppressPackageStartupMessages({
  library(survey)
  library(broom)
})

pooled <- arrow::read_parquet(file.path(PROCESSED_DIR, "analytic_sample.parquet")) %>%
  mutate(
    RIAGENDR = factor(RIAGENDR, labels = c("Male", "Female")),
    RIDRETH = factor(RIDRETH),
    SMQ020 = factor(SMQ020),
    cycle = factor(cycle)
  )

design <- svydesign(ids = ~cycle_psu, strata = ~cycle_strata,
                     weights = ~pooled_weight, data = pooled, nest = TRUE)

base_covars <- "RIDAGEYR + RIAGENDR + RIDRETH + INDFMPIR + SMQ020 + PA_active + BMXBMI"

cat("=== (a) Cycle as covariate in the primary DII -> log(hsCRP) model ===\n")
m_cyc <- svyglm(as.formula(paste("log_hscrp ~ scale(DII_ALL) + cycle +", base_covars)), design = design)
print(summary(m_cyc)$coefficients[c("scale(DII_ALL)", "cycle2017-2020", "cycle2021-2023"), ])

cat("\n=== (b) DII x cycle interaction (heterogeneity across cycles/assay changes) ===\n")
m_int <- svyglm(as.formula(paste("log_hscrp ~ scale(DII_ALL) * cycle +", base_covars)), design = design)
print(regTermTest(m_int, "scale(DII_ALL):cycle"))

cat("\n=== (c) Per-cycle DII -> log(hsCRP) estimates ===\n")
for (cy in levels(pooled$cycle)) {
  d <- subset(design, cycle == cy)
  m <- svyglm(as.formula(paste("log_hscrp ~ scale(DII_ALL) +", base_covars)), design = d)
  tt <- tidy(m, conf.int = TRUE) %>% filter(term == "scale(DII_ALL)")
  cat(sprintf("  %-14s beta=%.4f 95%%CI[%.4f, %.4f] p=%.3g (n=%d)\n",
              cy, tt$estimate, tt$conf.low, tt$conf.high, tt$p.value, nobs(m)))
}

cat("\n=== (d) Unbridged hsCRP sensitivity (raw assay values, no cross-instrument bridging) ===\n")
pooled_unbridged <- pooled %>% mutate(log_hscrp_raw = log(pmax(LBXHSCRP, 0.01)))
design_raw <- svydesign(ids = ~cycle_psu, strata = ~cycle_strata,
                         weights = ~pooled_weight, data = pooled_unbridged, nest = TRUE)
m_raw <- svyglm(as.formula(paste("log_hscrp_raw ~ scale(DII_ALL) + cycle +", base_covars)), design = design_raw)
tt_raw <- tidy(m_raw, conf.int = TRUE) %>% filter(term == "scale(DII_ALL)")
cat(sprintf("  Unbridged (raw assay values): beta=%.4f 95%%CI[%.4f, %.4f] p=%.3g (n=%d)\n",
            tt_raw$estimate, tt_raw$conf.low, tt_raw$conf.high, tt_raw$p.value, nobs(m_raw)))

m_bridged_cyc <- svyglm(as.formula(paste("log_hscrp ~ scale(DII_ALL) + cycle +", base_covars)), design = design)
tt_bridged <- tidy(m_bridged_cyc, conf.int = TRUE) %>% filter(term == "scale(DII_ALL)")
cat(sprintf("  Bridged (primary):             beta=%.4f 95%%CI[%.4f, %.4f] p=%.3g (n=%d)\n",
            tt_bridged$estimate, tt_bridged$conf.low, tt_bridged$conf.high, tt_bridged$p.value, nobs(m_bridged_cyc)))

dir.create(here::here("nhanes_inflammation_project", "results"), showWarnings = FALSE)
saveRDS(list(m_cyc = m_cyc, m_int = m_int, m_raw = m_raw, m_bridged_cyc = m_bridged_cyc),
        here::here("nhanes_inflammation_project", "results", "revision_cycle_effects.rds"))
cat("\nSaved -> nhanes_inflammation_project/results/revision_cycle_effects.rds\n")
