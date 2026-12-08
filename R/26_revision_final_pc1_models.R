# Final PC1 (no WBC, sign-flipped so higher = higher burden) outcome models,
# and the Table 1 breakdown for the (now demoted, secondary) exploratory
# 2-group split fit on this PC1. Also a quick cross-method stability check
# (k-means vs Mclust) on the same scores, for the shortened exploratory
# section -- a lighter check than the full 50-rep bootstrap run previously,
# appropriate now that this analysis is secondary rather than a main result.

source(here::here("nhanes_inflammation_project", "R", "00_config.R"))
suppressPackageStartupMessages({
  library(survey)
  library(broom)
  library(mclust)
})

pooled <- arrow::read_parquet(file.path(PROCESSED_DIR, "analytic_sample.parquet")) %>%
  mutate(RIAGENDR = factor(RIAGENDR, labels = c("Male", "Female")),
         RIDRETH = factor(RIDRETH), SMQ020 = factor(SMQ020), cycle = factor(cycle))
scores <- arrow::read_parquet(file.path(PROCESSED_DIR, "revision_phenotype_scores_nowbc.parquet"))
pooled <- pooled %>% inner_join(scores, by = c("SEQN", "cycle")) %>%
  mutate(phenotype_nowbc = relevel(factor(phenotype_nowbc), ref = "2"))

cat("Joined n =", nrow(pooled), "\n")
cat("Cluster sizes (unweighted):\n"); print(table(pooled$phenotype_nowbc))

design <- svydesign(ids = ~cycle_psu, strata = ~cycle_strata,
                     weights = ~pooled_weight, data = pooled, nest = TRUE)
cat("Weighted %:\n"); print(round(100 * svytable(~phenotype_nowbc, design) /
                                      sum(svytable(~phenotype_nowbc, design)), 1))

fasting <- pooled %>% filter(!is.na(pooled_fasting_weight), pooled_fasting_weight > 0)
design_fast <- svydesign(ids = ~cycle_psu, strata = ~cycle_strata,
                          weights = ~pooled_fasting_weight, data = fasting, nest = TRUE)

base_covars <- c("RIDAGEYR", "RIAGENDR", "RIDRETH", "INDFMPIR", "SMQ020", "PA_active", "cycle")
outcome_var <- c(HbA1c = "LBXGH", FastingGlu = "LBXGLU", HDL = "LBDHDD",
                  Triglycerides = "LBXTR", SBP = "sbp_mean", DBP = "dbp_mean",
                  BMI = "BMXBMI", Waist = "BMXWAIST")
is_fasting <- c(FALSE, TRUE, FALSE, TRUE, FALSE, FALSE, FALSE, FALSE); names(is_fasting) <- names(outcome_var)
is_bmi_outcome <- names(outcome_var) %in% c("BMI", "Waist"); names(is_bmi_outcome) <- names(outcome_var)

cat("\n=== Final PC1 (no WBC) continuous outcome models, BMI-adjusted ===\n")
pc1_models <- lapply(names(outcome_var), function(lab) {
  y <- outcome_var[lab]
  d <- if (is_fasting[lab]) design_fast else design
  cv <- base_covars
  if (!is_bmi_outcome[lab]) cv <- c(cv, "BMXBMI")
  f <- svyglm(as.formula(paste(y, "~ PC1 +", paste(cv, collapse = " + "))), design = d)
  tidy(f, conf.int = TRUE) %>% filter(term == "PC1") %>% mutate(outcome = lab, n = nobs(f))
})
pc1_tab <- bind_rows(pc1_models)
pc1_tab$q <- p.adjust(pc1_tab$p.value, method = "BH")
print(pc1_tab[, c("outcome", "n", "estimate", "conf.low", "conf.high", "p.value", "q")], digits = 3)

cat("\n=== Same models, no BMI adjustment ===\n")
pc1_models_nobmi <- lapply(names(outcome_var), function(lab) {
  y <- outcome_var[lab]
  d <- if (is_fasting[lab]) design_fast else design
  f <- svyglm(as.formula(paste(y, "~ PC1 +", paste(base_covars, collapse = " + "))), design = d)
  tidy(f, conf.int = TRUE) %>% filter(term == "PC1") %>% mutate(outcome = lab, n = nobs(f))
})
pc1_tab_nobmi <- bind_rows(pc1_models_nobmi)
pc1_tab_nobmi$q <- p.adjust(pc1_tab_nobmi$p.value, method = "BH")
print(pc1_tab_nobmi[, c("outcome", "estimate", "conf.low", "conf.high", "q")], digits = 3)

cat("\n=== Table 1 analog: characteristics by exploratory group (no-WBC PCA) ===\n")
groups <- list(Overall = design, "1" = subset(design, phenotype_nowbc == "1"),
               "2" = subset(design, phenotype_nowbc == "2"))
for (nm in names(groups)) {
  d <- groups[[nm]]
  cat("\n---", nm, "(n=", nrow(d$variables), ") ---\n")
  m1 <- svymean(~RIDAGEYR + BMXBMI + BMXWAIST, d, na.rm = TRUE)
  print(round(coef(m1), 1))
  mf <- svymean(~RIAGENDR, d, na.rm = TRUE); cat("Female%:", round(100 * coef(mf)["RIAGENDRFemale"], 1), "\n")
  q <- svyquantile(~LBXHSCRP_bridged + LBXWBCSI + NLR, d, c(.25, .5, .75), na.rm = TRUE)
  print(q)
}

cat("\n=== Quick cross-method stability check (k-means vs Mclust) ===\n")
scoresA <- as.matrix(pooled[, c("PC1", "PC2")])
set.seed(20261207)
mc <- Mclust(scoresA, G = 2:6)
km <- kmeans(scoresA, centers = mc$G, nstart = 50)
cat("Mclust G =", mc$G, "| ARI vs k-means (same G):", round(adjustedRandIndex(mc$classification, km$cluster), 3), "\n")

dir.create(here::here("nhanes_inflammation_project", "results", "tables"), recursive = TRUE, showWarnings = FALSE)
write.csv(pc1_tab, here::here("nhanes_inflammation_project", "results", "tables", "revision_pc1_nowbc_models.csv"), row.names = FALSE)
write.csv(pc1_tab_nobmi, here::here("nhanes_inflammation_project", "results", "tables", "revision_pc1_nowbc_models_nobmi.csv"), row.names = FALSE)
cat("\nSaved.\n")
