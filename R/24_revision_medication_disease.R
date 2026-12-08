# Revision fix for M4/M5: exclude participants on anti-inflammatory/lipid/
# antidiabetic medication or with a diagnosed condition that plausibly drives
# both the phenotype and the outcome, as an alternative explanation for
# Phenotype 1 (older, divergent pattern).
#
# Data constraint discovered during this build: NCHS changed the prescription
# medication instrument for 2021-2023 (RXQ_RX_L) to a simple "any Rx / banded
# count" question; drug name, and therefore drug class, "were not collected
# in this survey cycle" (NCHS documentation). This means a precise statin/
# steroid flag from the drug-class lookup (RXQ_DRUG) can only be built for
# 2015-2016 and 2017-March 2020. Two tiers are used here:
#   Tier 1 (all 3 cycles, primary): diagnosed diabetes/CVD/cancer (DIQ010,
#     MCQ160B-F, MCQ220), antidiabetic medication (DIQ050/DIQ070), and
#     cholesterol-lowering medication as a statin proxy (BPQ100D for 2015-16/
#     2017-2020; BPQ101D for 2021-2023 -- NCHS consolidated the two-step
#     BPQ090D/100D question into one BPQ101D item for this cycle).
#   Tier 2 (2015-2016 + 2017-March 2020 only, supplementary): precise statin
#     and systemic-corticosteroid flags from RXQ_RX + RXQ_DRUG class lookup.

source(here::here("nhanes_inflammation_project", "R", "00_config.R"))
suppressPackageStartupMessages({
  library(survey)
  library(broom)
})

get_rp <- function(path) arrow::read_parquet(ensure_downloaded(path))

# ---- Tier 1: cross-cycle diagnosis + self-reported medication flags ----
# Sub-questions (DIQ050/DIQ070, BPQ100D) are only ASKED when a gating
# question was answered Yes, so NA there means "not applicable / implicitly
# No", not "unknown". `%in% TRUE` turns that NA into FALSE (0) correctly,
# instead of poisoning the downstream OR-chain with NA as plain `==1` would.
yes <- function(x) as.integer(x %in% TRUE)

build_tier1 <- function(cycle_name, diq_path, mcq_path, bpq_path, chol_var) {
  diq <- get_rp(diq_path) %>% transmute(SEQN, dx_diabetes = yes(DIQ010 == 1),
                                          on_antidiab = yes(DIQ050 == 1 | DIQ070 == 1))
  mcq <- get_rp(mcq_path) %>% transmute(
    SEQN,
    dx_cvd = yes(MCQ160B == 1 | MCQ160C == 1 | MCQ160D == 1 | MCQ160E == 1 | MCQ160F == 1),
    dx_cancer = yes(MCQ220 == 1)
  )
  bpq_raw <- get_rp(bpq_path)
  bpq <- if (chol_var == "BPQ101D") {
    bpq_raw %>% transmute(SEQN, on_cholesterol_med = yes(BPQ101D == 1))
  } else {
    bpq_raw %>% transmute(SEQN, on_cholesterol_med = yes(BPQ100D == 1))
  }
  diq %>% full_join(mcq, by = "SEQN") %>% full_join(bpq, by = "SEQN") %>%
    mutate(cycle = cycle_name)
}

tier1 <- bind_rows(
  build_tier1("2015-2016", "data/2015-2016/Questionnaire/DIQ_I.parquet",
              "data/2015-2016/Questionnaire/MCQ_I.parquet", "data/2015-2016/Questionnaire/BPQ_I.parquet", "BPQ100D"),
  build_tier1("2017-2020", "data/2017-2020/Questionnaire/P_DIQ.parquet",
              "data/2017-2020/Questionnaire/P_MCQ.parquet", "data/2017-2020/Questionnaire/P_BPQ.parquet", "BPQ100D"),
  build_tier1("2021-2023", "data/2021-2023/Questionnaire/DIQ_L.parquet",
              "data/2021-2023/Questionnaire/MCQ_L.parquet", "data/2021-2023/Questionnaire/BPQ_L.parquet", "BPQ101D")
)
cat("Tier 1 (all 3 cycles) flag prevalence:\n")
print(colMeans(tier1[, c("dx_diabetes", "on_antidiab", "dx_cvd", "dx_cancer", "on_cholesterol_med")], na.rm = TRUE))

# ---- Tier 2: precise drug-class flags, 2015-2016 + 2017-2020 only ----
build_tier2 <- function(cycle_name, rxq_rx_path, rxq_drug_path) {
  rx <- get_rp(rxq_rx_path) %>% filter(RXDUSE == 1) %>% select(SEQN, RXDDRGID)
  drug <- get_rp(rxq_drug_path)
  class_cols <- grep("^RXDDCN|^RXDICN", names(drug), value = TRUE)
  drug_long <- drug %>%
    select(RXDDRGID, all_of(class_cols)) %>%
    tidyr::pivot_longer(all_of(class_cols), values_to = "class", values_drop_na = TRUE) %>%
    filter(class != "") %>%
    distinct(RXDDRGID, class)
  is_statin <- drug_long %>% filter(grepl("HMG-COA REDUCTASE", class)) %>% distinct(RXDDRGID) %>% pull(RXDDRGID)
  is_steroid <- drug_long %>% filter(class %in% c("GLUCOCORTICOIDS", "ADRENAL CORTICAL STEROIDS")) %>%
    distinct(RXDDRGID) %>% pull(RXDDRGID)
  rx %>%
    mutate(is_statin = RXDDRGID %in% is_statin, is_steroid = RXDDRGID %in% is_steroid) %>%
    group_by(SEQN) %>%
    summarise(on_statin_precise = as.integer(any(is_statin)),
              on_steroid_precise = as.integer(any(is_steroid)), .groups = "drop") %>%
    mutate(cycle = cycle_name)
}

tier2 <- bind_rows(
  build_tier2("2015-2016", "data/2015-2016/Questionnaire/RXQ_RX_I.parquet", "data/2015-2016/Questionnaire/RXQ_DRUG.parquet"),
  build_tier2("2017-2020", "data/2017-2020/Questionnaire/P_RXQ_RX.parquet", "data/2017-2020/Questionnaire/RXQ_DRUG.parquet")
)
cat("\nTier 2 (2015-2016 + 2017-2020 only) flag prevalence among people with >=1 current medication:\n")
print(colMeans(tier2[, c("on_statin_precise", "on_steroid_precise")], na.rm = TRUE))
cat("(population prevalence, i.e. including people on zero medications, printed after the join below)\n")

# ---- Join onto the main analytic sample ----
pooled <- arrow::read_parquet(file.path(PROCESSED_DIR, "analytic_sample.parquet")) %>%
  mutate(RIAGENDR = factor(RIAGENDR, labels = c("Male", "Female")),
         RIDRETH = factor(RIDRETH), SMQ020 = factor(SMQ020))
scores <- arrow::read_parquet(file.path(PROCESSED_DIR, "revision_phenotype_scores.parquet"))

pooled <- pooled %>%
  left_join(tier1, by = c("SEQN", "cycle")) %>%
  left_join(tier2, by = c("SEQN", "cycle")) %>%
  left_join(scores %>% select(SEQN, cycle, PC1, phenotype_corrected), by = c("SEQN", "cycle")) %>%
  mutate(
    # Tier 2 is built only from people with >=1 current-medication row, so
    # absence from that join means "reported zero medications", i.e. 0, not NA.
    on_statin_precise = tidyr::replace_na(on_statin_precise, 0),
    on_steroid_precise = tidyr::replace_na(on_steroid_precise, 0),
    phenotype_corrected = relevel(factor(phenotype_corrected), ref = "2")
  )

any_flag <- with(pooled, dx_diabetes == 1 | dx_cvd == 1 | dx_cancer == 1 |
                   on_antidiab == 1 | on_cholesterol_med == 1)
cat("\nn with any Tier-1 flag (diagnosed disease or antidiabetic/cholesterol medication):",
    sum(any_flag, na.rm = TRUE), "/", sum(!is.na(any_flag)), "\n")

excl <- pooled %>% filter(!any_flag %in% TRUE)
cat("Analytic sample after Tier-1 exclusion:", nrow(excl), "(from", nrow(pooled), ")\n")

base_covars <- "RIDAGEYR + RIAGENDR + RIDRETH + INDFMPIR + SMQ020 + PA_active + BMXBMI"

design_excl <- svydesign(ids = ~cycle_psu, strata = ~cycle_strata,
                          weights = ~pooled_weight, data = excl, nest = TRUE)
m_excl <- svyglm(as.formula(paste("log_hscrp ~ scale(DII_ALL) +", base_covars)), design = design_excl)
tt_excl <- tidy(m_excl, conf.int = TRUE) %>% filter(term == "scale(DII_ALL)")
cat(sprintf("\nDII -> log(hsCRP), excluding flagged participants: beta=%.4f 95%%CI[%.4f, %.4f] p=%.3g (n=%d)\n",
            tt_excl$estimate, tt_excl$conf.low, tt_excl$conf.high, tt_excl$p.value, nobs(m_excl)))

design_full <- svydesign(ids = ~cycle_psu, strata = ~cycle_strata,
                          weights = ~pooled_weight, data = pooled, nest = TRUE)
m_full <- svyglm(as.formula(paste("log_hscrp ~ scale(DII_ALL) +", base_covars)), design = design_full)
tt_full <- tidy(m_full, conf.int = TRUE) %>% filter(term == "scale(DII_ALL)")
cat(sprintf("DII -> log(hsCRP), full sample (comparison):           beta=%.4f 95%%CI[%.4f, %.4f] p=%.3g (n=%d)\n",
            tt_full$estimate, tt_full$conf.low, tt_full$conf.high, tt_full$p.value, nobs(m_full)))

cat("\n=== PC1 incremental value after Tier-1 exclusion (does it survive?) ===\n")
m_pc1_excl <- svyglm(as.formula(paste("log_hscrp ~ scale(DII_ALL) + PC1 +", base_covars)), design = design_excl)
print(regTermTest(m_pc1_excl, ~PC1))

cat("\n=== Phenotype characterization after Tier-1 exclusion ===\n")
excl_design_pheno <- svydesign(ids = ~cycle_psu, strata = ~cycle_strata,
                                weights = ~pooled_weight, data = excl, nest = TRUE)
cat("Phenotype sizes (unweighted) after exclusion:\n"); print(table(excl$phenotype_corrected))
cat("Weighted %:\n"); print(round(100 * svytable(~phenotype_corrected, excl_design_pheno) /
                                      sum(svytable(~phenotype_corrected, excl_design_pheno)), 1))

cat("\n=== Tier 2 supplementary check (2015-2016 + 2017-2020 only, precise statin/steroid) ===\n")
two_cycle <- pooled %>% filter(cycle %in% c("2015-2016", "2017-2020"))
any_flag2 <- with(two_cycle, dx_diabetes == 1 | dx_cvd == 1 | dx_cancer == 1 | on_antidiab == 1 |
                    on_cholesterol_med == 1 | on_statin_precise == 1 | on_steroid_precise == 1)
excl2 <- two_cycle %>% filter(!any_flag2 %in% TRUE)
cat("Two-cycle subsample: n =", nrow(two_cycle), "-> after full Tier1+Tier2 exclusion: n =", nrow(excl2), "\n")
design_excl2 <- svydesign(ids = ~cycle_psu, strata = ~cycle_strata,
                           weights = ~pooled_weight, data = excl2, nest = TRUE)
m_excl2 <- svyglm(as.formula(paste("log_hscrp ~ scale(DII_ALL) +", base_covars)), design = design_excl2)
tt_excl2 <- tidy(m_excl2, conf.int = TRUE) %>% filter(term == "scale(DII_ALL)")
cat(sprintf("DII -> log(hsCRP), two-cycle + precise statin/steroid excluded: beta=%.4f 95%%CI[%.4f, %.4f] p=%.3g (n=%d)\n",
            tt_excl2$estimate, tt_excl2$conf.low, tt_excl2$conf.high, tt_excl2$p.value, nobs(m_excl2)))

dir.create(here::here("nhanes_inflammation_project", "results", "tables"), recursive = TRUE, showWarnings = FALSE)
write.csv(data.frame(analysis = c("full_sample", "tier1_excluded", "tier1+tier2_excluded_2cycle"),
                      n = c(nobs(m_full), nobs(m_excl), nobs(m_excl2)),
                      beta = c(tt_full$estimate, tt_excl$estimate, tt_excl2$estimate),
                      p = c(tt_full$p.value, tt_excl$p.value, tt_excl2$p.value)),
          here::here("nhanes_inflammation_project", "results", "tables", "revision_medication_disease_sensitivity.csv"),
          row.names = FALSE)
cat("\nSaved -> results/tables/revision_medication_disease_sensitivity.csv\n")
