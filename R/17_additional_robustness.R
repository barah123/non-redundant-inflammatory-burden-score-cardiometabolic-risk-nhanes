# Remaining robustness items flagged earlier but not yet run:
#  (a) Day-1 vs. two-day-average DII recall sensitivity (methodological risk
#      explicitly named in the proposal, sec. 11 / "day-1 vs two-day recall").
#  (b) FDR correction, done PROPERLY SCOPED: separate families per analytic
#      tier rather than one pooled correction across everything. Pooling a
#      pre-specified primary confirmatory test (Aim 1) into the same family
#      as a 24-test secondary screening battery (Aim 3) is not standard
#      practice -- it would dilute/inflate significance across tiers that
#      don't share a hypothesis-generating purpose. Three families instead:
#        Family A: Aim 1 primary exposures (DII, HEI2020, AHEI)      n=3
#        Family B: WP4 nonlinearity + effect-modification tests      n=5
#        Family C: Aim 3 phenotype x outcome tests (already done)    n=24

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

primary_covars <- "RIDAGEYR + RIAGENDR + RIDRETH + INDFMPIR + SMQ020 + PA_active + BMXBMI"

# ---- (a) Day-1 vs two-day-average DII recall ------------------------------
cat("=== (a) Day-1 vs. two-day-average DII recall sensitivity ===\n")

get_dii_day1_day2 <- function(cycle_name) {
  cfg <- CYCLES[[cycle_name]]
  dii <- arrow::read_parquet(ensure_downloaded(cfg$dii))
  dii %>% filter(RECALL == "day1_day2", !is.na(DII_ALL)) %>%
    transmute(SEQN, DII_ALL_2DAY = DII_ALL, cycle = cycle_name)
}
dii_2day <- dplyr::bind_rows(lapply(names(CYCLES), get_dii_day1_day2))
cat("Two-day DII available:", nrow(dii_2day), "across all cycles ( vs. day-1 n =",
    sum(!is.na(pooled$DII_ALL)), ")\n")

pooled_2day <- pooled %>%
  select(-DII_ALL) %>%
  inner_join(dii_2day, by = c("SEQN", "cycle")) %>%
  rename(DII_ALL = DII_ALL_2DAY) %>%
  filter(!is.na(DII_ALL))

design_day1 <- svydesign(ids = ~cycle_psu, strata = ~cycle_strata,
                          weights = ~pooled_weight, data = pooled, nest = TRUE)
m_day1 <- svyglm(as.formula(paste("log_hscrp ~ scale(DII_ALL) +", primary_covars)), design = design_day1)
tt_day1 <- tidy(m_day1) %>% filter(term == "scale(DII_ALL)")

design_2day <- svydesign(ids = ~cycle_psu, strata = ~cycle_strata,
                          weights = ~pooled_weight, data = pooled_2day, nest = TRUE)
m_2day <- svyglm(as.formula(paste("log_hscrp ~ scale(DII_ALL) +", primary_covars)), design = design_2day)
tt_2day <- tidy(m_2day) %>% filter(term == "scale(DII_ALL)")

cat(sprintf("Day-1 recall      (n=%d): beta=%.4f p=%.3g\n", nobs(m_day1), tt_day1$estimate, tt_day1$p.value))
cat(sprintf("Two-day average   (n=%d): beta=%.4f p=%.3g\n", nobs(m_2day), tt_2day$estimate, tt_2day$p.value))

# ---- (b) Properly scoped FDR correction -----------------------------------
cat("\n=== (b) FDR correction by analytic family (Benjamini-Hochberg) ===\n")

primary <- readRDS(here::here("nhanes_inflammation_project", "results", "primary_survey_models.rds"))
famA_p <- sapply(primary, function(r) {
  tt <- tidy(r$model4)
  tt$p.value[grepl("^scale", tt$term)]
})
cat("\nFamily A -- Aim 1 primary exposures (n=3):\n")
famA <- data.frame(test = names(famA_p), p_raw = famA_p, q_BH = p.adjust(famA_p, method = "BH"))
print(famA, row.names = FALSE)

wp4 <- readRDS(here::here("nhanes_inflammation_project", "results", "wp4_nonlinear_interaction.rds"))
famB_names <- c("Nonlinearity (spline vs linear)", "DII x Sex", "DII x Age group", "DII x BMI category", "DII x Physical activity")
# Nonlinearity uses the saved design-aware Rao-Scott+F LRT p-value from
# 10_nonlinear_interaction.R (nonlin_test$p there) -- NOT a fresh
# regTermTest() on the spline term, which tests a different null (whether
# DII matters at all, combining linear+nonlinear) and is already known
# significant from the Aim 1 model; it is not a nonlinearity test.
famB_p <- c(
  wp4$nonlin_p,
  regTermTest(wp4$interactions$sex, "DII_ALL:RIAGENDR")$p,
  regTermTest(wp4$interactions$age, "DII_ALL:age_group")$p,
  regTermTest(wp4$interactions$bmi, "DII_ALL:bmi_cat")$p,
  regTermTest(wp4$interactions$pa, "DII_ALL:PA_active")$p
)
cat("\nFamily B -- WP4 nonlinearity / effect-modification tests (n=5):\n")
famB <- data.frame(test = famB_names, p_raw = famB_p, q_BH = p.adjust(famB_p, method = "BH"))
print(famB, row.names = FALSE)

aim3 <- readRDS(here::here("nhanes_inflammation_project", "results", "aim3_outcome_models.rds"))
famC_p <- unlist(lapply(aim3, function(r) r$tidy$p.value))
cat("\nFamily C -- Aim 3 phenotype x outcome tests (n=24, as reported in 09_outcome_models.R):\n")
cat("  raw p<.05:", sum(famC_p < .05), "/", length(famC_p),
    " | BH q<.05:", sum(p.adjust(famC_p, method = "BH") < .05), "/", length(famC_p), "\n")

dir.create(here::here("nhanes_inflammation_project", "results"), showWarnings = FALSE)
saveRDS(list(day1 = tt_day1, day2 = tt_2day, famA = famA, famB = famB,
             famC_p = famC_p, famC_q = p.adjust(famC_p, method = "BH")),
        here::here("nhanes_inflammation_project", "results", "wp6_additional_robustness.rds"))
cat("\nSaved -> nhanes_inflammation_project/results/wp6_additional_robustness.rds\n")
