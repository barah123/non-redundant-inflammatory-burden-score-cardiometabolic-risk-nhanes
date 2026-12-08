# Shared configuration for the dietary-inflammation NHANES pipeline.
# Primary analysis window: 2015-2016 + 2017-March 2020 + 2021-2023
# (hsCRP available + coherent CBC framework; see CLAUDE.md / proposal doc sec. 5.2).

suppressPackageStartupMessages({
  library(arrow)
  library(dplyr)
})

HF_BASE <- "https://huggingface.co/datasets/jamesjiadazhan/NHANES/resolve/main"
RAW_DIR <- here::here("nhanes_inflammation_project", "data_raw")
PROCESSED_DIR <- here::here("nhanes_inflammation_project", "data_processed")

# Per-cycle file map and analytic-weight choice.
#
# Weight choice is a documented judgment call, not a single CDC-mandated rule:
# the analytic sample requires BOTH a completed day-1 dietary recall (for DII)
# AND a completed blood draw (for hsCRP/CBC). For 2015-2016 and 2017-Mar2020,
# hsCRP/CBC came from the general MEC blood draw with no separate phlebotomy
# weight, so the day-1 dietary weight (the more selective of the two available
# weights in practice) is used as the base. For 2021-2023, blood draws moved to
# a dedicated phlebotomy subsample with its own weight (WTPH2YR, documented on
# HSCRP_L), which is the more restrictive constraint there, so it is used as
# the base instead. This choice should be revisited as a sensitivity analysis
# (Work Package 6: "alternative adjustment sets" / "weighted vs unweighted").
CYCLES <- list(
  "2015-2016" = list(
    demo    = "data/2015-2016/Demographics/DEMO_I.parquet",
    cbc     = "data/2015-2016/Laboratory/CBC_I.parquet",
    hscrp   = "data/2015-2016/Laboratory/HSCRP_I.parquet",
    bmx     = "data/2015-2016/Examination/BMX_I.parquet",
    bpx     = "data/2015-2016/Examination/BPX_I.parquet",
    ghb     = "data/2015-2016/Laboratory/GHB_I.parquet",
    glu     = "data/2015-2016/Laboratory/GLU_I.parquet",
    hdl     = "data/2015-2016/Laboratory/HDL_I.parquet",
    trigly  = "data/2015-2016/Laboratory/TRIGLY_I.parquet",
    dr1tot  = "data/2015-2016/Dietary/DR1TOT_I.parquet",
    dii     = "data/2015-2016/dietaryindex/DII.parquet",
    hei2020 = "data/2015-2016/dietaryindex/HEI2020.parquet",
    ahei    = "data/2015-2016/dietaryindex/AHEI.parquet",
    smq     = "data/2015-2016/Questionnaire/SMQ_I.parquet",
    paq     = "data/2015-2016/Questionnaire/PAQ_I.parquet",
    paq_style = "gpaq",
    base_weight_col = "WTDRD1",
    base_weight_source = "dr1tot",
    fasting_weight_col = "WTSAF2YR",
    duration_years = 2,
    hscrp_instrument = "DxC660i"
  ),
  "2017-2020" = list(
    demo    = "data/2017-2020/Demographics/P_DEMO.parquet",
    cbc     = "data/2017-2020/Laboratory/P_CBC.parquet",
    hscrp   = "data/2017-2020/Laboratory/P_HSCRP.parquet",
    bmx     = "data/2017-2020/Examination/P_BMX.parquet",
    bpx     = "data/2017-2020/Examination/P_BPXO.parquet",
    ghb     = "data/2017-2020/Laboratory/P_GHB.parquet",
    glu     = "data/2017-2020/Laboratory/P_GLU.parquet",
    hdl     = "data/2017-2020/Laboratory/P_HDL.parquet",
    trigly  = "data/2017-2020/Laboratory/P_TRIGLY.parquet",
    dr1tot  = "data/2017-2020/Dietary/P_DR1TOT.parquet",
    dii     = "data/2017-2020/dietaryindex/DII.parquet",
    hei2020 = "data/2017-2020/dietaryindex/HEI2020.parquet",
    ahei    = "data/2017-2020/dietaryindex/AHEI.parquet",
    smq     = "data/2017-2020/Questionnaire/P_SMQ.parquet",
    paq     = "data/2017-2020/Questionnaire/P_PAQ.parquet",
    paq_style = "gpaq",
    base_weight_col = "WTDRD1PP",
    base_weight_source = "dr1tot",
    fasting_weight_col = "WTSAFPRP",
    duration_years = 3.2,
    hscrp_instrument = "Cobas6000"
  ),
  "2021-2023" = list(
    demo    = "data/2021-2023/Demographics/DEMO_L.parquet",
    cbc     = "data/2021-2023/Laboratory/CBC_L.parquet",
    hscrp   = "data/2021-2023/Laboratory/HSCRP_L.parquet",
    bmx     = "data/2021-2023/Examination/BMX_L.parquet",
    bpx     = "data/2021-2023/Examination/BPXO_L.parquet",
    ghb     = "data/2021-2023/Laboratory/GHB_L.parquet",
    glu     = "data/2021-2023/Laboratory/GLU_L.parquet",
    hdl     = "data/2021-2023/Laboratory/HDL_L.parquet",
    trigly  = "data/2021-2023/Laboratory/TRIGLY_L.parquet",
    dr1tot  = "data/2021-2023/Dietary/DR1TOT_L.parquet",
    dii     = "data/2021-2023/dietaryindex/DII.parquet",
    hei2020 = "data/2021-2023/dietaryindex/HEI2020.parquet",
    ahei    = "data/2021-2023/dietaryindex/AHEI.parquet",
    smq     = "data/2021-2023/Questionnaire/SMQ_L.parquet",
    paq     = "data/2021-2023/Questionnaire/PAQ_L.parquet",
    paq_style = "ltpa2021",
    base_weight_col = "WTPH2YR",
    base_weight_source = "hscrp",
    fasting_weight_col = "WTSAF2YR",
    duration_years = 2,
    hscrp_instrument = "Cobas8000"
  )
)

TOTAL_DURATION_YEARS <- sum(vapply(CYCLES, function(x) x$duration_years, numeric(1)))

# hsCRP cross-instrument bridging equations, harmonization target = Cobas 6000 scale
# (the instrument used in the middle/largest 2017-March 2020 cycle).
# Source, verified directly against CDC source HTML (not a summarizer paraphrase):
#   https://wwwn.cdc.gov/Nchs/Data/Nhanes/Public/2021/DataFiles/HSCRP_L.htm
#   https://wwwn.cdc.gov/nchs/data/nhanes/public/2017/datafiles/HSCRP_J.htm
# Both pages report their equations in "mg/dL" in the prose, but this is a CDC
# documentation inconsistency: LBXHSCRP is defined in mg/L on both of the same
# pages, and only a near-1 slope / matching "X% higher" prose is consistent
# with applying these equations directly to the mg/L values as reported.
bridge_dxc660i_to_cobas6000 <- function(x) {
  # Forward eq, HSCRP_J: valid for DxC660i <= 23 mg/L. Above that range CDC
  # states there is insufficient power (n=7) to recommend an adjustment.
  out <- 0.8695 * x + 0.2954
  ifelse(x <= 23, out, x) # out-of-validated-range: leave unbridged, flag separately
}

bridge_cobas8000_to_cobas6000 <- function(x) {
  # Backward eq, HSCRP_L. No validated range restriction stated in the source doc.
  1.034 * x + 0.08946
}

harmonize_hscrp_to_cobas6000 <- function(value, instrument) {
  dplyr::case_when(
    instrument == "Cobas6000" ~ value,
    instrument == "DxC660i"   ~ bridge_dxc660i_to_cobas6000(value),
    instrument == "Cobas8000" ~ bridge_cobas8000_to_cobas6000(value),
    TRUE ~ NA_real_
  )
}

# Physical activity harmonization: leisure-time domain only (moderate +
# vigorous recreational activity), since that is the ONLY PA domain present
# in all 3 cycles. 2021-2023 (PAQ_L) dropped the work/transport/recreation
# GPAQ screener entirely in favor of a leisure-time-only instrument with
# flexible day/week/month/year periodicity -- source verified against CDC
# PAQ_L documentation. Output: weekly MET-minutes via standard GPAQ MET
# weights (moderate=4, vigorous=8), and a binary "meets WHO guideline"
# (>=600 MET-min/week) indicator, comparable across all 3 cycles.
na_if_sentinel <- function(x, max_valid) ifelse(!is.na(x) & x > max_valid, NA_real_, x)

compute_pa_gpaq <- function(paq) {
  paq %>%
    transmute(
      SEQN,
      vig_days = na_if_sentinel(PAQ655, 7),
      vig_min  = na_if_sentinel(PAD660, 720),
      mod_days = na_if_sentinel(PAQ670, 7),
      mod_min  = na_if_sentinel(PAD675, 720),
      weekly_vig_min = ifelse(PAQ650 == 1, vig_days * vig_min, 0),
      weekly_mod_min = ifelse(PAQ665 == 1, mod_days * mod_min, 0),
      total_met_min_week = weekly_mod_min * 4 + weekly_vig_min * 8
    ) %>%
    select(SEQN, total_met_min_week)
}

compute_pa_ltpa2021 <- function(paq) {
  unit_to_per_week <- function(u) dplyr::case_when(
    u == "D" ~ 7, u == "W" ~ 1, u == "M" ~ 12 / 52.1775, u == "Y" ~ 1 / 52.1775,
    TRUE ~ NA_real_
  )
  paq %>%
    transmute(
      SEQN,
      mod_q = na_if_sentinel(PAD790Q, 180), mod_min = na_if_sentinel(PAD800, 720),
      vig_q = na_if_sentinel(PAD810Q, 200), vig_min = na_if_sentinel(PAD820, 900),
      weekly_mod_min = ifelse(mod_q == 0, 0, mod_q * unit_to_per_week(PAD790U) * mod_min),
      weekly_vig_min = ifelse(vig_q == 0, 0, vig_q * unit_to_per_week(PAD810U) * vig_min),
      total_met_min_week = weekly_mod_min * 4 + weekly_vig_min * 8
    ) %>%
    select(SEQN, total_met_min_week)
}

compute_pa <- function(paq, style) {
  if (style == "gpaq") compute_pa_gpaq(paq) else compute_pa_ltpa2021(paq)
}

hf_url <- function(path) paste0(HF_BASE, "/", path)

ensure_downloaded <- function(remote_path, local_root = RAW_DIR) {
  local_path <- file.path(local_root, remote_path)
  dir.create(dirname(local_path), recursive = TRUE, showWarnings = FALSE)
  if (!file.exists(local_path)) {
    utils::download.file(hf_url(remote_path), local_path, mode = "wb", quiet = TRUE)
  }
  local_path
}
