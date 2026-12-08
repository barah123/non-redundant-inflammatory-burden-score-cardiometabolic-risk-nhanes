# Two quick revision items:
#  (M6) Sample-flow table reconciling N across cycles and stages.
#  (m1,m2) Sex-specific DII->log(hsCRP) estimates with full CIs in both log
#  and percent-change terms, so "not significant" isn't reported as "absent".

source(here::here("nhanes_inflammation_project", "R", "00_config.R"))
suppressPackageStartupMessages({
  library(survey)
  library(broom)
})

pooled <- arrow::read_parquet(file.path(PROCESSED_DIR, "analytic_sample.parquet")) %>%
  mutate(RIAGENDR = factor(RIAGENDR, labels = c("Male", "Female")),
         RIDRETH = factor(RIDRETH), SMQ020 = factor(SMQ020))

cat("=== Sample-flow table ===\n")
flow <- pooled %>% group_by(cycle) %>% summarise(
  n_complete_core = n(),
  n_hscrp_bridge_flagged = sum(hscrp_bridge_out_of_range),
  n_pa_missing = sum(is.na(PA_active)),
  n_bmi_missing = sum(is.na(BMXBMI)),
  .groups = "drop"
)
print(flow)
write.csv(flow, here::here("nhanes_inflammation_project", "results", "tables", "revision_sample_flow.csv"), row.names = FALSE)

cat("\n=== Sex-specific DII -> log(hsCRP), full CIs + percent-change ===\n")
base_covars <- "RIDAGEYR + RIDRETH + INDFMPIR + SMQ020 + PA_active + BMXBMI"
sex_est <- lapply(levels(pooled$RIAGENDR), function(s) {
  d <- pooled %>% filter(RIAGENDR == s)
  design <- svydesign(ids = ~cycle_psu, strata = ~cycle_strata, weights = ~pooled_weight,
                       data = d, nest = TRUE)
  m <- svyglm(as.formula(paste("log_hscrp ~ scale(DII_ALL) +", base_covars)), design = design)
  tt <- tidy(m, conf.int = TRUE) %>% filter(term == "scale(DII_ALL)") %>% mutate(sex = s, n = nobs(m))
  tt
}) %>% bind_rows()
sex_est$pct_change <- 100 * (exp(sex_est$estimate) - 1)
sex_est$pct_lo <- 100 * (exp(sex_est$conf.low) - 1)
sex_est$pct_hi <- 100 * (exp(sex_est$conf.high) - 1)
print(sex_est[, c("sex", "n", "estimate", "conf.low", "conf.high", "p.value", "pct_change", "pct_lo", "pct_hi")], digits = 3)
write.csv(sex_est, here::here("nhanes_inflammation_project", "results", "tables", "revision_sex_specific.csv"), row.names = FALSE)

cat("\n=== Overall effect in percent-change terms ===\n")
design_all <- svydesign(ids = ~cycle_psu, strata = ~cycle_strata, weights = ~pooled_weight,
                         data = pooled, nest = TRUE)
m_all <- svyglm(as.formula(paste("log_hscrp ~ scale(DII_ALL) +", base_covars)), design = design_all)
tt_all <- tidy(m_all, conf.int = TRUE) %>% filter(term == "scale(DII_ALL)")
cat(sprintf("Overall: %.1f%% higher hsCRP per SD DII (95%% CI %.1f%% to %.1f%%)\n",
            100*(exp(tt_all$estimate)-1), 100*(exp(tt_all$conf.low)-1), 100*(exp(tt_all$conf.high)-1)))
