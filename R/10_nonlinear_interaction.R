# Work Package 4: nonlinear dose-response (restricted cubic splines) and
# prespecified interactions for DII -> log(hsCRP), per the proposal's
# "prioritize a small number of biologically motivated interactions rather
# than testing every possible combination": sex, age group, BMI category,
# and physical activity (now available via 02_data_harmonization.R).

source(here::here("nhanes_inflammation_project", "R", "00_config.R"))
suppressPackageStartupMessages({
  library(survey)
  library(splines)
  library(broom)
})

pooled <- arrow::read_parquet(file.path(PROCESSED_DIR, "analytic_sample.parquet")) %>%
  mutate(
    RIAGENDR = factor(RIAGENDR, labels = c("Male", "Female")),
    RIDRETH = factor(RIDRETH),
    SMQ020 = factor(SMQ020),
    age_group = cut(RIDAGEYR, breaks = c(19, 39, 59, 120),
                     labels = c("20-39", "40-59", "60+")),
    bmi_cat = cut(BMXBMI, breaks = c(0, 18.5, 25, 30, 100),
                   labels = c("Underweight", "Normal", "Overweight", "Obese"))
  )

design <- svydesign(ids = ~cycle_psu, strata = ~cycle_strata,
                     weights = ~pooled_weight, data = pooled, nest = TRUE)

base_covars <- "RIDAGEYR + RIAGENDR + RIDRETH + INDFMPIR + SMQ020 + PA_active + BMXBMI"

cat("=== Nonlinear dose-response: DII -> log(hsCRP) ===\n")
m_linear <- svyglm(as.formula(paste("log_hscrp ~ DII_ALL +", base_covars)), design = design)
m_spline <- svyglm(as.formula(paste("log_hscrp ~ ns(DII_ALL, df = 4) +", base_covars)), design = design)

cat("Linear model: DII beta =", round(coef(m_linear)["DII_ALL"], 4),
    " p =", format(summary(m_linear)$coefficients["DII_ALL", 4], scientific = TRUE), "\n")

spline_test <- regTermTest(m_spline, "ns(DII_ALL, df = 4)")
cat("Spline model: joint Wald test of ns(DII_ALL, df=4) term, F =",
    round(spline_test$Ftest, 2), " p =", format(spline_test$p, scientific = TRUE), "\n")

nonlin_test <- tryCatch(anova(m_linear, m_spline), error = function(e) e)
nonlin_p <- NA_real_
if (inherits(nonlin_test, "error")) {
  cat("anova() nested-model nonlinearity test unavailable (", conditionMessage(nonlin_test),
      "); reporting AIC comparison instead.\n")
  cat("AIC linear =", round(AIC(m_linear)[2], 1), " | AIC spline =", round(AIC(m_spline)[2], 1), "\n")
} else {
  cat("Nonlinearity test (spline vs. linear):\n")
  print(nonlin_test)
  nonlin_p <- nonlin_test$p  # the design-aware Rao-Scott+F working LRT p-value;
                             # NOTE: this requires `design` in scope (as here) --
                             # recomputing anova() from saved m_linear/m_spline
                             # objects alone, without `design`, silently falls
                             # back to a plain F-test and gives a DIFFERENT,
                             # wrong-for-this-purpose p-value. Always read
                             # nonlin_p from here, never recompute downstream.
}

# Predicted dose-response curve (holding covariates at sample means/modes)
newdat <- pooled[rep(1, 100), ]
newdat$DII_ALL <- seq(quantile(pooled$DII_ALL, .01), quantile(pooled$DII_ALL, .99), length.out = 100)
for (v in c("RIDAGEYR", "INDFMPIR", "BMXBMI")) newdat[[v]] <- mean(pooled[[v]], na.rm = TRUE)
newdat$RIAGENDR <- factor("Female", levels = levels(pooled$RIAGENDR))
newdat$RIDRETH <- factor(names(sort(table(pooled$RIDRETH), decreasing = TRUE))[1], levels = levels(pooled$RIDRETH))
newdat$SMQ020 <- factor(names(sort(table(pooled$SMQ020), decreasing = TRUE))[1], levels = levels(pooled$SMQ020))
newdat$PA_active <- factor("Below_guideline", levels = levels(pooled$PA_active))
pred <- predict(m_spline, newdata = newdat, se.fit = TRUE)
dose_response <- data.frame(DII = newdat$DII_ALL, fit = as.numeric(pred),
                             se = as.numeric(SE(pred)))
cat("\nPredicted log(hsCRP) at DII decile points (spline model, other covars fixed at reference):\n")
print(round(dose_response[seq(1, 100, 11), ], 3))

# === Prespecified interactions ===
cat("\n\n=== Interaction: DII x Sex ===\n")
m_int1 <- svyglm(log_hscrp ~ DII_ALL * RIAGENDR + RIDAGEYR + RIDRETH + INDFMPIR +
                    SMQ020 + PA_active + BMXBMI, design = design)
print(regTermTest(m_int1, "DII_ALL:RIAGENDR"))

cat("\n=== Interaction: DII x Age group ===\n")
m_int2 <- svyglm(log_hscrp ~ DII_ALL * age_group + RIAGENDR + RIDRETH + INDFMPIR +
                    SMQ020 + PA_active + BMXBMI, design = design)
print(regTermTest(m_int2, "DII_ALL:age_group"))

cat("\n=== Interaction: DII x BMI category ===\n")
m_int3 <- svyglm(log_hscrp ~ DII_ALL * bmi_cat + RIDAGEYR + RIAGENDR + RIDRETH +
                    INDFMPIR + SMQ020 + PA_active, design = design)
print(regTermTest(m_int3, "DII_ALL:bmi_cat"))

cat("\n=== Interaction: DII x Physical activity ===\n")
m_int4 <- svyglm(log_hscrp ~ DII_ALL * PA_active + RIDAGEYR + RIAGENDR + RIDRETH +
                    INDFMPIR + SMQ020 + BMXBMI, design = design)
print(regTermTest(m_int4, "DII_ALL:PA_active"))

cat("\n=== Simple slopes (DII beta on log(hsCRP) within each stratum) ===\n")
all_covars <- c("RIDAGEYR", "RIAGENDR", "RIDRETH", "INDFMPIR", "SMQ020", "PA_active", "BMXBMI")
simple_slope <- function(data_subset, label, drop_var) {
  covars <- setdiff(all_covars, drop_var)
  # Any remaining factor covariate that degenerates to 1 level within this
  # subgroup must also be dropped, or model.matrix() errors on contrasts.
  subset_df <- data_subset
  for (v in intersect(covars, c("RIAGENDR", "RIDRETH", "SMQ020", "PA_active"))) {
    subset_df[[v]] <- droplevels(subset_df[[v]])
    if (nlevels(subset_df[[v]]) < 2) covars <- setdiff(covars, v)
  }
  result <- tryCatch({
    d <- svydesign(ids = ~cycle_psu, strata = ~cycle_strata, weights = ~pooled_weight,
                   data = subset_df, nest = TRUE)
    m <- svyglm(as.formula(paste("log_hscrp ~ DII_ALL +", paste(covars, collapse = " + "))), design = d)
    tidy(m) %>% filter(term == "DII_ALL")
  }, error = function(e) {
    cat(sprintf("  %-20s SKIPPED (%s)\n", label, conditionMessage(e)))
    NULL
  })
  if (!is.null(result)) {
    cat(sprintf("  %-20s beta=%.4f p=%.3g (n=%d)\n", label, result$estimate, result$p.value, nrow(subset_df)))
  }
}
for (s in levels(pooled$RIAGENDR)) simple_slope(filter(pooled, RIAGENDR == s), paste("Sex =", s), "RIAGENDR")
for (g in levels(pooled$age_group)) simple_slope(filter(pooled, age_group == g), paste("Age =", g), character(0))
for (b in levels(pooled$bmi_cat)) simple_slope(filter(pooled, bmi_cat == b), paste("BMI =", b), "BMXBMI")
for (p in levels(pooled$PA_active)) simple_slope(filter(pooled, PA_active == p), paste("PA =", p), "PA_active")

dir.create(here::here("nhanes_inflammation_project", "results"), showWarnings = FALSE)
saveRDS(list(m_linear = m_linear, m_spline = m_spline, dose_response = dose_response,
             nonlin_p = nonlin_p,
             interactions = list(sex = m_int1, age = m_int2, bmi = m_int3, pa = m_int4)),
        here::here("nhanes_inflammation_project", "results", "wp4_nonlinear_interaction.rds"))
cat("\nSaved -> nhanes_inflammation_project/results/wp4_nonlinear_interaction.rds\n")
