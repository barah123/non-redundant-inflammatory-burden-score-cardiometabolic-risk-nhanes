# Harmonize 2015-2016 + 2017-March 2020 + 2021-2023 into one pooled analytic
# sample: adults 20+, complete on DII (day-1), hsCRP, and the 5 CBC components.
#
# Key harmonization steps (see 00_config.R for sourcing/rationale):
#  - DII/HEI2020/AHEI files are long-format; filter RECALL == "day1".
#  - hsCRP bridged onto the Cobas 6000 scale across instrument changes.
#  - Blood pressure harmonized across the BPX (auscultatory, 2015-2016,
#    4 readings) vs BPXO (oscillometric, 2017+, 3 readings) protocol change.
#  - Pooled survey weight = cycle's dietary/phlebotomy base weight, scaled by
#    cycle duration / total duration (7.2 years).
#  - SDMVPSU/SDMVSTRA are only unique WITHIN a cycle in the raw files; this
#    script makes them globally unique by prefixing with the cycle label.

source(here::here("nhanes_inflammation_project", "R", "00_config.R"))
suppressPackageStartupMessages(library(tidyr))

read_rp <- function(path) arrow::read_parquet(path)

harmonize_cycle <- function(cycle_name) {
  cfg <- CYCLES[[cycle_name]]
  get <- function(field) read_rp(ensure_downloaded(cfg[[field]]))

  demo <- get("demo")
  ridreth_col <- if ("RIDRETH3" %in% names(demo)) "RIDRETH3" else "RIDRETH1"
  demo <- demo %>%
    transmute(SEQN, RIDAGEYR, RIAGENDR,
              RIDRETH = .data[[ridreth_col]],
              DMDEDUC2 = if ("DMDEDUC2" %in% names(demo)) DMDEDUC2 else NA_real_,
              INDFMPIR, SDMVPSU, SDMVSTRA) %>%
    filter(RIDAGEYR >= 20)

  cbc <- get("cbc") %>%
    select(SEQN, LBXWBCSI, LBDNENO, LBDLYMNO, LBDMONO, LBXPLTSI)

  hscrp_raw <- get("hscrp")
  wt_from_hscrp <- cfg$base_weight_source == "hscrp"
  hscrp <- hscrp_raw %>%
    { if (wt_from_hscrp) select(., SEQN, LBXHSCRP, base_weight = all_of(cfg$base_weight_col))
      else select(., SEQN, LBXHSCRP) }

  dr1tot <- get("dr1tot")
  wt_from_dr1tot <- cfg$base_weight_source == "dr1tot"
  if (wt_from_dr1tot) {
    dr1tot <- dr1tot %>% select(SEQN, base_weight = all_of(cfg$base_weight_col))
  } else {
    dr1tot <- dr1tot %>% select(SEQN)
  }

  dii <- get("dii") %>%
    filter(RECALL == "day1", !is.na(DII_ALL)) %>%
    select(SEQN, DII_ALL, DII_NOETOH)

  hei2020 <- get("hei2020") %>%
    filter(RECALL == "day1", !is.na(HEI2020_ALL)) %>%
    select(SEQN, HEI2020_ALL)

  ahei <- get("ahei") %>%
    filter(RECALL == "day1", !is.na(AHEI_ALL)) %>%
    select(SEQN, AHEI_ALL)

  bmx <- get("bmx") %>% select(SEQN, BMXBMI, BMXWAIST)

  bpx <- get("bpx")
  if ("BPXSY1" %in% names(bpx)) {
    bpx <- bpx %>%
      rowwise() %>%
      mutate(sbp_mean = mean(c(BPXSY1, BPXSY2, BPXSY3, BPXSY4), na.rm = TRUE),
             dbp_mean = mean(c(BPXDI1, BPXDI2, BPXDI3, BPXDI4), na.rm = TRUE)) %>%
      ungroup() %>%
      select(SEQN, sbp_mean, dbp_mean)
  } else {
    bpx <- bpx %>%
      rowwise() %>%
      mutate(sbp_mean = mean(c(BPXOSY1, BPXOSY2, BPXOSY3), na.rm = TRUE),
             dbp_mean = mean(c(BPXODI1, BPXODI2, BPXODI3), na.rm = TRUE)) %>%
      ungroup() %>%
      select(SEQN, sbp_mean, dbp_mean)
  }
  bpx <- bpx %>% mutate(across(c(sbp_mean, dbp_mean), ~ ifelse(is.nan(.x), NA_real_, .x)))

  ghb <- get("ghb") %>% select(SEQN, LBXGH)
  glu <- get("glu") %>% select(SEQN, LBXGLU, fasting_weight = all_of(cfg$fasting_weight_col))
  hdl <- get("hdl") %>% select(SEQN, LBDHDD)
  trigly_raw <- get("trigly")
  # 2021-2023 renamed LBXTR -> LBXTLG ("Triglyceride (mg/dL)"); same analyte/units
  # per CDC TRIGLY_L documentation, not a methodology change.
  trigly <- if ("LBXTR" %in% names(trigly_raw)) {
    trigly_raw %>% select(SEQN, LBXTR)
  } else {
    trigly_raw %>% select(SEQN, LBXTR = LBXTLG)
  }
  # SMQ020 codes 7 (Refused) / 9 (Don't know) are sentinels, not substantive
  # smoking-status categories; recode to NA (affects 19/16319 participants).
  smq <- get("smq") %>% select(SEQN, SMQ020) %>% mutate(SMQ020 = ifelse(SMQ020 %in% c(7, 9), NA_real_, SMQ020))
  pa <- compute_pa(get("paq"), cfg$paq_style)

  out <- demo %>%
    inner_join(hscrp, by = "SEQN") %>%
    inner_join(cbc, by = "SEQN") %>%
    inner_join(dii, by = "SEQN") %>%
    inner_join(dr1tot, by = "SEQN", suffix = c("", "_dr1")) %>%
    left_join(hei2020, by = "SEQN") %>%
    left_join(ahei, by = "SEQN") %>%
    left_join(bmx, by = "SEQN") %>%
    left_join(bpx, by = "SEQN") %>%
    left_join(ghb, by = "SEQN") %>%
    left_join(glu, by = "SEQN") %>%
    left_join(hdl, by = "SEQN") %>%
    left_join(trigly, by = "SEQN") %>%
    left_join(smq, by = "SEQN") %>%
    left_join(pa, by = "SEQN")

  # base_weight may have arrived from hscrp (wt_from_hscrp) or dr1tot
  # (wt_from_dr1tot); dplyr's join suffixing above is defused by selecting
  # only one of the two sources into a column literally named base_weight.
  if (!"base_weight" %in% names(out)) stop("base_weight column missing for ", cycle_name)

  out <- out %>%
    mutate(
      cycle = cycle_name,
      hscrp_instrument = cfg$hscrp_instrument,
      LBXHSCRP_bridged = harmonize_hscrp_to_cobas6000(LBXHSCRP, hscrp_instrument),
      hscrp_bridge_out_of_range = hscrp_instrument == "DxC660i" & LBXHSCRP > 23,
      cycle_psu = paste(cycle_name, SDMVPSU, sep = "_"),
      cycle_strata = paste(cycle_name, SDMVSTRA, sep = "_"),
      pooled_weight = base_weight * (cfg$duration_years / TOTAL_DURATION_YEARS),
      pooled_fasting_weight = fasting_weight * (cfg$duration_years / TOTAL_DURATION_YEARS)
    ) %>%
    filter(!is.na(base_weight), base_weight > 0)

  out
}

pooled <- dplyr::bind_rows(lapply(names(CYCLES), harmonize_cycle))

# Derived CBC-based inflammatory indices (Work Package 1 / sec 6.3 of the proposal)
pooled <- pooled %>%
  mutate(
    NLR = LBDNENO / LBDLYMNO,
    PLR = LBXPLTSI / LBDLYMNO,
    MLR = LBDMONO / LBDLYMNO,
    SII = LBXPLTSI * LBDNENO / LBDLYMNO,
    log_hscrp = log(pmax(LBXHSCRP_bridged, 0.01)),
    PA_active = ifelse(is.na(total_met_min_week), NA_character_,
                        ifelse(total_met_min_week >= 600, "Meets_guideline", "Below_guideline")),
    PA_active = factor(PA_active, levels = c("Below_guideline", "Meets_guideline"))
  ) %>%
  filter(if_all(c(LBXHSCRP, LBDNENO, LBDLYMNO, LBDMONO, LBXPLTSI, DII_ALL), ~ !is.na(.x))) %>%
  filter(is.finite(NLR), is.finite(PLR), is.finite(MLR), is.finite(SII))

dir.create(PROCESSED_DIR, recursive = TRUE, showWarnings = FALSE)
arrow::write_parquet(pooled, file.path(PROCESSED_DIR, "analytic_sample.parquet"))
saveRDS(pooled, file.path(PROCESSED_DIR, "analytic_sample.rds"))

message("Harmonization complete. n = ", nrow(pooled))
message("By cycle:")
print(table(pooled$cycle))
message("hsCRP bridged out-of-validated-range (2015-16, DxC660i > 23 mg/L, flagged not adjusted): ",
        sum(pooled$hscrp_bridge_out_of_range))
message("Saved -> ", file.path(PROCESSED_DIR, "analytic_sample.parquet"))
