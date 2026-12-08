# Revision fix for M1: does the corrected PC1 score (now that M2's ratio
# coupling is fixed, see 19_revision_pca_raw.R / 19b) or the corrected
# 2-group phenotype add anything to a model that already has hsCRP? Also
# folds in M4 (BMI with/without) since both share the same model-building
# code. Fasting-weight bug flagged in the earlier draft script is fixed here:
# fasting glucose and triglycerides get their OWN svydesign built on
# pooled_fasting_weight, not the main pooled_weight.

source(here::here("nhanes_inflammation_project", "R", "00_config.R"))
suppressPackageStartupMessages({
  library(survey)
  library(broom)
})

pooled <- arrow::read_parquet(file.path(PROCESSED_DIR, "analytic_sample.parquet"))
scores <- arrow::read_parquet(file.path(PROCESSED_DIR, "revision_phenotype_scores.parquet"))

pooled <- pooled %>%
  inner_join(scores, by = c("SEQN", "cycle")) %>%
  mutate(
    RIAGENDR = factor(RIAGENDR, labels = c("Male", "Female")),
    RIDRETH = factor(RIDRETH),
    SMQ020 = factor(SMQ020),
    cycle = factor(cycle),
    phenotype_corrected = relevel(phenotype_corrected, ref = "2") # ref = larger, lower-burden group
  )
cat("Joined n =", nrow(pooled), "(excludes 12 WBC>20 outliers not scored)\n")
cat("Corrected phenotype sizes:\n"); print(table(pooled$phenotype_corrected))

design_main <- svydesign(ids = ~cycle_psu, strata = ~cycle_strata,
                          weights = ~pooled_weight, data = pooled, nest = TRUE)
fasting <- pooled %>% filter(!is.na(pooled_fasting_weight), pooled_fasting_weight > 0)
design_fast <- svydesign(ids = ~cycle_psu, strata = ~cycle_strata,
                          weights = ~pooled_fasting_weight, data = fasting, nest = TRUE)

base_covars <- c("RIDAGEYR", "RIAGENDR", "RIDRETH", "INDFMPIR", "SMQ020", "PA_active", "cycle")
outcome_var <- c(HbA1c = "LBXGH", FastingGlu = "LBXGLU", HDL = "LBDHDD",
                  Triglycerides = "LBXTR", SBP = "sbp_mean", DBP = "dbp_mean",
                  BMI = "BMXBMI", Waist = "BMXWAIST")
is_fasting <- c(FALSE, TRUE, FALSE, TRUE, FALSE, FALSE, FALSE, FALSE)
names(is_fasting) <- names(outcome_var)
is_bmi_outcome <- names(outcome_var) %in% c("BMI", "Waist")
names(is_bmi_outcome) <- names(outcome_var)

wR2 <- function(fit, w, y_name, data) {
  idx <- as.numeric(rownames(model.frame(fit)))
  yy <- data[[y_name]][idx]
  w_sub <- w[idx]
  ybar <- weighted.mean(yy, w_sub, na.rm = TRUE)
  1 - sum(w_sub * (yy - fitted(fit))^2, na.rm = TRUE) / sum(w_sub * (yy - ybar)^2, na.rm = TRUE)
}

run_one <- function(outcome_label, with_bmi) {
  y <- outcome_var[outcome_label]
  use_fast <- is_fasting[outcome_label]
  d <- if (use_fast) design_fast else design_main
  dat <- if (use_fast) fasting else pooled
  w <- weights(d)
  cv <- base_covars
  if (with_bmi && !is_bmi_outcome[outcome_label]) cv <- c(cv, "BMXBMI")
  cv_str <- paste(cv, collapse = " + ")

  f0 <- svyglm(as.formula(paste(y, "~", cv_str)), design = d)
  f1 <- svyglm(as.formula(paste(y, "~ log_hscrp +", cv_str)), design = d)
  f2 <- svyglm(as.formula(paste(y, "~ log_hscrp + PC1 +", cv_str)), design = d)
  f3 <- svyglm(as.formula(paste(y, "~ log_hscrp + phenotype_corrected +", cv_str)), design = d)
  f4 <- svyglm(as.formula(paste(y, "~ PC1 +", cv_str)), design = d)

  data.frame(
    outcome = outcome_label, bmi_adj = with_bmi, n = nobs(f1),
    R2_cov = wR2(f0, w, y, dat), R2_crp = wR2(f1, w, y, dat),
    R2_crp_pc1 = wR2(f2, w, y, dat), R2_crp_pheno = wR2(f3, w, y, dat),
    R2_pc1_only = wR2(f4, w, y, dat),
    p_pc1_given_crp = regTermTest(f2, ~PC1)$p,
    p_pheno_given_crp = regTermTest(f3, ~phenotype_corrected)$p
  )
}

cat("\n=== Incremental value of PC1 / corrected phenotype beyond hsCRP alone ===\n")
inc_tab <- bind_rows(
  lapply(names(outcome_var), run_one, with_bmi = TRUE),
  lapply(names(outcome_var), run_one, with_bmi = FALSE)
)
inc_tab$dR2_pc1 <- inc_tab$R2_crp_pc1 - inc_tab$R2_crp
inc_tab$dR2_pheno <- inc_tab$R2_crp_pheno - inc_tab$R2_crp
inc_tab$q_pc1 <- p.adjust(inc_tab$p_pc1_given_crp, method = "BH")
inc_tab$q_pheno <- p.adjust(inc_tab$p_pheno_given_crp, method = "BH")
print(inc_tab, digits = 3)

dir.create(here::here("nhanes_inflammation_project", "results", "tables"), recursive = TRUE, showWarnings = FALSE)
write.csv(inc_tab, here::here("nhanes_inflammation_project", "results", "tables", "revision_incremental_value.csv"),
          row.names = FALSE)

cat("\n=== Continuous PC1 models (beta, 95% CI, p), BMI-adjusted ===\n")
pc1_models <- lapply(names(outcome_var), function(lab) {
  y <- outcome_var[lab]
  use_fast <- is_fasting[lab]
  d <- if (use_fast) design_fast else design_main
  cv <- base_covars
  if (!is_bmi_outcome[lab]) cv <- c(cv, "BMXBMI")
  f <- svyglm(as.formula(paste(y, "~ PC1 +", paste(cv, collapse = " + "))), design = d)
  tidy(f, conf.int = TRUE) %>% filter(term == "PC1") %>% mutate(outcome = lab)
})
pc1_tab <- bind_rows(pc1_models)
pc1_tab$q <- p.adjust(pc1_tab$p.value, method = "BH")
print(pc1_tab, digits = 3)
write.csv(pc1_tab, here::here("nhanes_inflammation_project", "results", "tables", "revision_pc1_continuous_models.csv"),
          row.names = FALSE)

saveRDS(list(inc_tab = inc_tab, pc1_tab = pc1_tab),
        here::here("nhanes_inflammation_project", "results", "revision_incremental_value.rds"))
cat("\nSaved -> results/tables/revision_incremental_value.csv, revision_pc1_continuous_models.csv\n")
