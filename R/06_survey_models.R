# Primary inferential models: dietary inflammatory/quality indices vs log(hsCRP),
# properly accounting for the NHANES complex survey design (Stage 7 of the
# proposal's R workflow). This supersedes any unweighted/WLS-only directional
# check done during the initial feasibility pass -- this is PSU+strata correct.

source(here::here("nhanes_inflammation_project", "R", "00_config.R"))
suppressPackageStartupMessages({
  library(survey)
  library(broom)
})

pooled <- arrow::read_parquet(file.path(PROCESSED_DIR, "analytic_sample.parquet")) %>%
  mutate(
    RIAGENDR = factor(RIAGENDR, labels = c("Male", "Female")),
    RIDRETH = factor(RIDRETH),
    SMQ020 = factor(SMQ020)
  )

design <- svydesign(
  ids = ~cycle_psu,
  strata = ~cycle_strata,
  weights = ~pooled_weight,
  data = pooled,
  nest = TRUE
)

fit_sequence <- function(exposure_var) {
  f <- function(rhs) as.formula(paste("log_hscrp ~", rhs))
  list(
    model1 = svyglm(f(paste0("scale(", exposure_var, ") + RIDAGEYR + RIAGENDR")), design = design),
    model2 = svyglm(f(paste0("scale(", exposure_var, ") + RIDAGEYR + RIAGENDR + RIDRETH + INDFMPIR")), design = design),
    model3 = svyglm(f(paste0("scale(", exposure_var, ") + RIDAGEYR + RIAGENDR + RIDRETH + INDFMPIR + SMQ020")), design = design),
    model4 = svyglm(f(paste0("scale(", exposure_var, ") + RIDAGEYR + RIAGENDR + RIDRETH + INDFMPIR + SMQ020 + PA_active + BMXBMI")), design = design)
  )
}

report_exposure <- function(exposure_var, label) {
  cat("\n==============================\n", label, " (", exposure_var, ") -> log(hsCRP)\n==============================\n", sep = "")
  models <- fit_sequence(exposure_var)
  for (nm in names(models)) {
    tt <- tidy(models[[nm]], conf.int = TRUE)
    row <- tt[grepl("^scale", tt$term), ]
    cat(sprintf("  %-7s n=%d  beta=%.4f  95%%CI[%.4f, %.4f]  p=%.2e\n",
                nm, nobs(models[[nm]]), row$estimate, row$conf.low, row$conf.high, row$p.value))
  }
  models
}

results <- list(
  DII = report_exposure("DII_ALL", "Dietary Inflammatory Index"),
  HEI2020 = report_exposure("HEI2020_ALL", "Healthy Eating Index 2020"),
  AHEI = report_exposure("AHEI_ALL", "Alternate Healthy Eating Index")
)

dir.create(here::here("nhanes_inflammation_project", "results"), showWarnings = FALSE)
saveRDS(results, here::here("nhanes_inflammation_project", "results", "primary_survey_models.rds"))

cat("\nFully adjusted (model4) summaries:\n")
for (nm in names(results)) {
  cat("\n---", nm, "---\n")
  print(summary(results[[nm]]$model4)$coefficients[2, ])
}

cat("\nSaved -> nhanes_inflammation_project/results/primary_survey_models.rds\n")
