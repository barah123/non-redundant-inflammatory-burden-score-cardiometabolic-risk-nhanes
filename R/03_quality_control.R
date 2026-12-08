# Sample-selection funnel, missingness, and basic descriptive QC on the
# pooled harmonized analytic sample (Stage 6 of the proposal's R workflow).

source(here::here("nhanes_inflammation_project", "R", "00_config.R"))

pooled <- arrow::read_parquet(file.path(PROCESSED_DIR, "analytic_sample.parquet"))

cat("=== Analytic sample size by cycle ===\n")
print(table(pooled$cycle))
cat("\nTotal pooled n:", nrow(pooled), "\n")

cat("\n=== Outcome availability (within the complete-case exposure/inflammation sample) ===\n")
outcome_vars <- c(LBXGH = "HbA1c", LBXGLU = "Fasting glucose", LBDHDD = "HDL",
                   LBXTR = "Triglycerides", BMXBMI = "BMI", BMXWAIST = "Waist",
                   sbp_mean = "Mean SBP", dbp_mean = "Mean DBP")
for (v in names(outcome_vars)) {
  n_avail <- sum(!is.na(pooled[[v]]))
  cat(sprintf("  %-18s: %5d / %d (%.1f%%)\n", outcome_vars[v], n_avail, nrow(pooled),
              100 * n_avail / nrow(pooled)))
}

cat("\n=== hsCRP bridging summary ===\n")
print(table(pooled$cycle, pooled$hscrp_instrument))
cat("Out-of-validated-range (2015-16 DxC660i > 23 mg/L, left unbridged, flagged):",
    sum(pooled$hscrp_bridge_out_of_range), "\n")

cat("\n=== hsCRP > 10 mg/L (candidate sensitivity exclusion, acute inflammation) ===\n")
n_high <- sum(pooled$LBXHSCRP_bridged > 10, na.rm = TRUE)
cat(sprintf("  %d / %d (%.1f%%)\n", n_high, nrow(pooled), 100 * n_high / nrow(pooled)))

cat("\n=== Covariate missingness ===\n")
covars <- c("RIDAGEYR", "RIAGENDR", "RIDRETH", "DMDEDUC2", "INDFMPIR", "SMQ020", "BMXBMI")
for (v in covars) {
  n_miss <- sum(is.na(pooled[[v]]))
  cat(sprintf("  %-10s: %d missing (%.1f%%)\n", v, n_miss, 100 * n_miss / nrow(pooled)))
}

cat("\n=== Exposure/outcome distributions ===\n")
print(summary(pooled$DII_ALL))
print(summary(pooled$LBXHSCRP_bridged))

cat("\n=== Survey design variable completeness ===\n")
for (v in c("SDMVPSU", "SDMVSTRA", "pooled_weight")) {
  cat(sprintf("  %-14s: %d non-missing / %d\n", v, sum(!is.na(pooled[[v]])), nrow(pooled)))
}
n_psu_per_stratum <- pooled %>% dplyr::count(cycle_strata, cycle_psu) %>%
  dplyr::count(cycle_strata, name = "n_psu")
cat("Strata with only 1 PSU (would break variance estimation without a singleton option):",
    sum(n_psu_per_stratum$n_psu < 2), "/", nrow(n_psu_per_stratum), "\n")
