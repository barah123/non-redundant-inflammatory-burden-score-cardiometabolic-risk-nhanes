# =============================================================================
# 18_manuscript_tables.R
# Builds the manuscript table set from saved pipeline results:
#   Table 1  Participant characteristics, overall and by inflammatory phenotype
#   Table 2  Dietary indices and inflammatory biomarkers, overall
#   Table 3  Aim 1: survey-weighted DII/HEI-2020/AHEI models vs log(hsCRP)
#   Table 4  WP4: nonlinearity and effect-modification tests
#   Table 5  Aim 3: phenotype x cardiometabolic outcome associations
#   Table S1 Robustness and sensitivity analyses (WP6 + additional)
# Every table is written as CSV (results/tables/) and assembled into one
# Word document (results/tables/Manuscript_Tables.docx).
# =============================================================================

source(here::here("nhanes_inflammation_project", "R", "00_config.R"))
suppressPackageStartupMessages({
  library(survey)
  library(broom)
  library(flextable)
  library(officer)
})

TAB_DIR <- here::here("nhanes_inflammation_project", "results", "tables")
dir.create(TAB_DIR, recursive = TRUE, showWarnings = FALSE)
RES <- here::here("nhanes_inflammation_project", "results")

pooled <- arrow::read_parquet(file.path(PROCESSED_DIR, "analytic_sample_with_phenotype.parquet")) %>%
  mutate(
    RIAGENDR_f = factor(RIAGENDR, labels = c("Male", "Female")),
    RIDRETH_f  = factor(RIDRETH),
    SMQ020_f   = factor(SMQ020, labels = c("Yes", "No")),
    PA_active  = factor(PA_active),
    phenotype  = factor(phenotype, levels = c("3", "2", "4", "1"))
  )

design_all <- svydesign(ids = ~cycle_psu, strata = ~cycle_strata,
                         weights = ~pooled_weight, data = pooled, nest = TRUE)

fmt1 <- function(x, d = 1) formatC(x, digits = d, format = "f")
pfmt <- function(p) ifelse(p < 0.001, "<0.001", fmt1(p, 3))

# =============================================================================
# Table 1: Participant characteristics, overall + by phenotype
# =============================================================================
cat("Building Table 1...\n")

cont_vars <- c("RIDAGEYR" = "Age, years", "INDFMPIR" = "Income-to-poverty ratio",
               "BMXBMI" = "BMI, kg/m2", "BMXWAIST" = "Waist circumference, cm")
cat_vars  <- list(
  "Female, %"            = list(var = "RIAGENDR_f", level = "Female"),
  "Ever smoker (>=100 cigarettes lifetime), %" = list(var = "SMQ020_f", level = "Yes"),
  "Meets PA guideline, %"= list(var = "PA_active",  level = "Meets_guideline")
)

weighted_cont_row <- function(design, var, label) {
  m <- svymean(reformulate(var), design, na.rm = TRUE)
  sprintf("%s (%s)", fmt1(coef(m)), fmt1(SE(m)))
}
weighted_cat_row <- function(design, var, level, label) {
  tab <- svymean(reformulate(paste0("factor(", var, ")")), design, na.rm = TRUE)
  nm <- grep(paste0(level, "$"), names(coef(tab)), value = TRUE)
  if (length(nm) == 0) return("--")
  sprintf("%s (%s)", fmt1(100 * coef(tab)[nm]), fmt1(100 * SE(tab)[nm]))
}

groups <- list(Overall = design_all)
for (g in levels(pooled$phenotype)) {
  groups[[paste0("Phenotype ", g)]] <- subset(design_all, phenotype == g)
}

t1 <- data.frame(Characteristic = c("N (unweighted)", cont_vars, names(cat_vars)))
for (gname in names(groups)) {
  d <- groups[[gname]]
  n_unweighted <- nrow(d$variables)
  rows <- c(as.character(n_unweighted))
  for (v in names(cont_vars)) rows <- c(rows, weighted_cont_row(d, v, cont_vars[v]))
  for (lbl in names(cat_vars)) {
    cv <- cat_vars[[lbl]]
    rows <- c(rows, weighted_cat_row(d, cv$var, cv$level, lbl))
  }
  t1[[gname]] <- rows
}
write.csv(t1, file.path(TAB_DIR, "Table1_characteristics.csv"), row.names = FALSE)
cat("  Table 1: n rows =", nrow(t1), "\n")

# =============================================================================
# Table 2: Dietary indices and inflammatory biomarkers, overall
# =============================================================================
cat("Building Table 2...\n")

normal_vars <- c("DII_ALL" = "Dietary Inflammatory Index (DII)",
                  "HEI2020_ALL" = "Healthy Eating Index 2020",
                  "AHEI_ALL" = "Alternate Healthy Eating Index")
skew_vars <- c("LBXHSCRP_bridged" = "hsCRP, mg/L", "LBXWBCSI" = "WBC, 1000 cells/uL",
               "NLR" = "Neutrophil:lymphocyte ratio", "PLR" = "Platelet:lymphocyte ratio",
               "MLR" = "Monocyte:lymphocyte ratio", "SII" = "Systemic immune-inflammation index")

t2_rows <- list()
for (v in names(normal_vars)) {
  m <- svymean(reformulate(v), design_all, na.rm = TRUE)
  t2_rows[[length(t2_rows) + 1]] <- data.frame(Variable = normal_vars[v],
                                                 Summary = sprintf("%s (%s)", fmt1(coef(m), 2), fmt1(SE(m), 2)),
                                                 Statistic = "Weighted mean (SE)")
}
for (v in names(skew_vars)) {
  q <- svyquantile(reformulate(v), design_all, quantiles = c(.25, .5, .75), na.rm = TRUE)
  qv <- as.numeric(q[[1]][, 1])
  t2_rows[[length(t2_rows) + 1]] <- data.frame(Variable = skew_vars[v],
                                                 Summary = sprintf("%s (%s, %s)", fmt1(qv[2], 2), fmt1(qv[1], 2), fmt1(qv[3], 2)),
                                                 Statistic = "Weighted median (IQR)")
}
t2 <- do.call(rbind, t2_rows)
write.csv(t2, file.path(TAB_DIR, "Table2_dietary_biomarkers.csv"), row.names = FALSE)
cat("  Table 2: n rows =", nrow(t2), "\n")

# =============================================================================
# Table 3: Aim 1 survey-weighted models
# =============================================================================
cat("Building Table 3...\n")

primary <- readRDS(file.path(RES, "primary_survey_models.rds"))
t3_rows <- list()
for (exposure in names(primary)) {
  for (model_nm in names(primary[[exposure]])) {
    m <- primary[[exposure]][[model_nm]]
    tt <- tidy(m, conf.int = TRUE) %>% filter(grepl("^scale", term))
    t3_rows[[length(t3_rows) + 1]] <- data.frame(
      Exposure = exposure, Model = model_nm, N = nobs(m),
      Beta = fmt1(tt$estimate, 3),
      CI95 = sprintf("%s, %s", fmt1(tt$conf.low, 3), fmt1(tt$conf.high, 3)),
      P = pfmt(tt$p.value)
    )
  }
}
t3 <- do.call(rbind, t3_rows)
write.csv(t3, file.path(TAB_DIR, "Table3_aim1_models.csv"), row.names = FALSE)
cat("  Table 3: n rows =", nrow(t3), "\n")

# =============================================================================
# Table 4: WP4 nonlinearity + effect modification
# =============================================================================
cat("Building Table 4...\n")

wp4 <- readRDS(file.path(RES, "wp4_nonlinear_interaction.rds"))
int_tests <- list(
  "DII x Sex" = regTermTest(wp4$interactions$sex, "DII_ALL:RIAGENDR"),
  "DII x Age group" = regTermTest(wp4$interactions$age, "DII_ALL:age_group"),
  "DII x BMI category" = regTermTest(wp4$interactions$bmi, "DII_ALL:bmi_cat"),
  "DII x Physical activity" = regTermTest(wp4$interactions$pa, "DII_ALL:PA_active")
)
t4 <- data.frame(
  Test = c("Nonlinearity (4-df spline vs. linear)", names(int_tests)),
  F_stat = c(NA, sapply(int_tests, function(x) fmt1(x$Ftest, 2))),
  DF = c(NA, sapply(int_tests, function(x) paste(x$df, x$ddf, sep = ", "))),
  P = c(pfmt(wp4$nonlin_p), sapply(int_tests, function(x) pfmt(x$p)))
)
write.csv(t4, file.path(TAB_DIR, "Table4_nonlinear_interaction.csv"), row.names = FALSE)
cat("  Table 4: n rows =", nrow(t4), "\n")

# =============================================================================
# Table 5: Aim 3 phenotype x outcome associations
# =============================================================================
cat("Building Table 5...\n")

aim3 <- readRDS(file.path(RES, "aim3_outcome_models.rds"))
OUTCOME_LAB <- c(HbA1c = "HbA1c (%)", FastingGlu = "Fasting glucose (mg/dL)",
                 HDL = "HDL (mg/dL)", Triglycerides = "Triglycerides (mg/dL)",
                 SBP = "Systolic BP (mmHg)", DBP = "Diastolic BP (mmHg)",
                 BMI = "BMI (kg/m2)", Waist = "Waist (cm)")
famC_p <- unlist(lapply(aim3, function(r) r$tidy$p.value))
famC_q <- p.adjust(famC_p, method = "BH")
t5_rows <- list(); k <- 1
for (nm in names(aim3)) {
  tt <- aim3[[nm]]$tidy
  for (i in seq_len(nrow(tt))) {
    t5_rows[[length(t5_rows) + 1]] <- data.frame(
      Outcome = OUTCOME_LAB[nm], Phenotype = sub("^phenotype", "", tt$term[i]),
      Beta = fmt1(tt$estimate[i], 2),
      CI95 = sprintf("%s, %s", fmt1(tt$conf.low[i], 2), fmt1(tt$conf.high[i], 2)),
      P = pfmt(tt$p.value[i]), Q_BH = pfmt(famC_q[k])
    )
    k <- k + 1
  }
}
t5 <- do.call(rbind, t5_rows)
write.csv(t5, file.path(TAB_DIR, "Table5_aim3_outcomes.csv"), row.names = FALSE)
cat("  Table 5: n rows =", nrow(t5), "\n")

# =============================================================================
# Table S1: Robustness and sensitivity analyses
# =============================================================================
cat("Building Table S1...\n")

wp6 <- readRDS(file.path(RES, "wp6_robustness.rds"))
wp6b <- readRDS(file.path(RES, "wp6_additional_robustness.rds"))

tt_full <- tidy(wp6$m_full) %>% filter(term == "scale(DII_ALL)")
tt_low  <- tidy(wp6$m_lowcrp) %>% filter(term == "scale(DII_ALL)")
mi_row  <- wp6$mi_pooled[wp6$mi_pooled$term == "scale(DII_ALL)", ]

ts1 <- data.frame(
  Analysis = c(
    "Primary (complete-case, full sample)",
    "Sensitivity: exclude hsCRP > 10 mg/L",
    "Sensitivity: multiple imputation (m=5)",
    "Sensitivity: two-day-average DII recall (vs. day-1 primary)"
  ),
  N = c(nobs(wp6$m_full), nobs(wp6$m_lowcrp), nrow(pooled), NA_integer_),
  Beta = c(fmt1(tt_full$estimate, 4), fmt1(tt_low$estimate, 4), fmt1(mi_row$estimate, 4), fmt1(wp6b$day2$estimate, 4)),
  P = c(pfmt(tt_full$p.value), pfmt(tt_low$p.value), pfmt(mi_row$p.value), pfmt(wp6b$day2$p.value))
)
write.csv(ts1, file.path(TAB_DIR, "TableS1_robustness.csv"), row.names = FALSE)
cat("  Table S1: n rows =", nrow(ts1), "\n")

# =============================================================================
# Combined Word document
# =============================================================================
cat("Assembling Manuscript_Tables.docx...\n")

mk_ft <- function(df, caption) {
  ft <- flextable(df) %>%
    set_caption(caption) %>%
    fontsize(size = 9, part = "all") %>%
    font(fontname = "Arial", part = "all") %>%
    bold(part = "header") %>%
    autofit()
  ft
}

doc <- read_docx()
tables_to_add <- list(
  list(df = t1, cap = "Table 1. Participant characteristics, overall and by inflammatory phenotype (survey-weighted mean (SE) or % (SE)). n=16,319 (Table 1 phenotype columns n=16,307, excluding 12 leukocytosis outliers)."),
  list(df = t2, cap = "Table 2. Dietary indices and inflammatory biomarkers, survey-weighted (n=16,319)."),
  list(df = t3, cap = "Table 3. Aim 1: survey-weighted association of dietary indices with log(hsCRP), sequential models (n=14,298-16,319)."),
  list(df = t4, cap = "Table 4. Nonlinearity and effect-modification tests for DII -> log(hsCRP)."),
  list(df = t5, cap = "Table 5. Aim 3: inflammatory phenotype vs. cardiometabolic outcomes (reference = Phenotype 3, largest, lowest-burden group). Q_BH = Benjamini-Hochberg adjusted p within this 24-test family."),
  list(df = ts1, cap = "Table S1. Robustness and sensitivity analyses for the primary DII -> log(hsCRP) association.")
)
for (t in tables_to_add) {
  doc <- doc %>% body_add_par(t$cap, style = "heading 2") %>%
    body_add_flextable(mk_ft(t$df, t$cap)) %>%
    body_add_par("", style = "Normal")
}
print(doc, target = file.path(TAB_DIR, "Manuscript_Tables.docx"))

cat("\nAll tables saved to", TAB_DIR, "\n")
