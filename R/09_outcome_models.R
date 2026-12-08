# Aim 3: do the inflammatory phenotypes from 08_phenotype_clustering.R
# differ in cardiometabolic outcomes? (Work Package 5). Non-fasting outcomes
# use the main pooled design; fasting glucose/triglycerides require the
# fasting-subsample weight (WTSAF2YR/WTSAFPRP family), per the proposal's
# explicit warning that fasting labs have more restrictive eligibility.

source(here::here("nhanes_inflammation_project", "R", "00_config.R"))
suppressPackageStartupMessages({
  library(survey)
  library(broom)
})

pooled <- arrow::read_parquet(file.path(PROCESSED_DIR, "analytic_sample_with_phenotype.parquet")) %>%
  mutate(
    RIAGENDR = factor(RIAGENDR, labels = c("Male", "Female")),
    RIDRETH = factor(RIDRETH),
    SMQ020 = factor(SMQ020),
    phenotype = relevel(factor(phenotype), ref = "3") # ref = largest, lowest-burden group
  )

cat("Phenotype reference group = 3 (largest, lowest inflammatory burden)\n")
cat("n with phenotype assigned:", nrow(pooled), "(excludes the", "WBC>20 clustering exclusions)\n\n")

design <- svydesign(ids = ~cycle_psu, strata = ~cycle_strata,
                     weights = ~pooled_weight, data = pooled, nest = TRUE)

fasting <- pooled %>% filter(!is.na(pooled_fasting_weight), pooled_fasting_weight > 0)
design_fasting <- svydesign(ids = ~cycle_psu, strata = ~cycle_strata,
                             weights = ~pooled_fasting_weight, data = fasting, nest = TRUE)

base_covars <- "RIDAGEYR + RIAGENDR + RIDRETH + INDFMPIR + SMQ020 + PA_active"

run_outcome <- function(outcome, label, use_fasting = FALSE, adjust_bmi = TRUE) {
  rhs <- paste0("phenotype + ", base_covars, if (adjust_bmi) " + BMXBMI" else "")
  f <- as.formula(paste(outcome, "~", rhs))
  d <- if (use_fasting) design_fasting else design
  m <- svyglm(f, design = d)
  tt <- tidy(m, conf.int = TRUE) %>% filter(grepl("^phenotype", term))
  cat(sprintf("\n--- %s (n=%d) ---\n", label, nobs(m)))
  for (i in seq_len(nrow(tt))) {
    cat(sprintf("  %-14s beta=%7.3f  95%%CI[%7.3f, %7.3f]  p=%.3g\n",
                tt$term[i], tt$estimate[i], tt$conf.low[i], tt$conf.high[i], tt$p.value[i]))
  }
  list(model = m, tidy = tt)
}

results <- list(
  HbA1c         = run_outcome("LBXGH", "HbA1c (%)"),
  FastingGlu    = run_outcome("LBXGLU", "Fasting glucose (mg/dL)", use_fasting = TRUE),
  HDL           = run_outcome("LBDHDD", "HDL cholesterol (mg/dL)"),
  Triglycerides = run_outcome("LBXTR", "Triglycerides (mg/dL)", use_fasting = TRUE),
  SBP           = run_outcome("sbp_mean", "Mean systolic BP (mmHg)"),
  DBP           = run_outcome("dbp_mean", "Mean diastolic BP (mmHg)"),
  BMI           = run_outcome("BMXBMI", "BMI (kg/m2)", adjust_bmi = FALSE),
  Waist         = run_outcome("BMXWAIST", "Waist circumference (cm)", adjust_bmi = FALSE)
)

cat("\n\n=== Multiple-testing context ===\n")
cat("8 outcomes x 3 phenotype contrasts = 24 tests performed above.\n")
all_p <- unlist(lapply(results, function(r) r$tidy$p.value))
bh <- p.adjust(all_p, method = "BH")
cat("Raw p < .05:", sum(all_p < .05), "/", length(all_p), "\n")
cat("Benjamini-Hochberg significant (q < .05):", sum(bh < .05), "/", length(all_p), "\n")

dir.create(here::here("nhanes_inflammation_project", "results"), showWarnings = FALSE)
saveRDS(results, here::here("nhanes_inflammation_project", "results", "aim3_outcome_models.rds"))
cat("\nSaved -> nhanes_inflammation_project/results/aim3_outcome_models.rds\n")
