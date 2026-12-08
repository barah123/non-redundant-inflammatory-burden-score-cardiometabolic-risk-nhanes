# =============================================================================
# 16_figure_aim3_forest.R
# Figure 3: Aim 3 headline result -- the inflammatory-burden component (PC1,
# derived from hsCRP + the 4 differential counts, no WBC) vs cardiometabolic
# outcomes, from 26_revision_final_pc1_models.R (pc1_tab, BMI-adjusted;
# matches Table 5 exactly). Units differ by outcome, so each panel gets its
# own free x-scale; a dashed null-effect rule at 0 is common to every panel.
# PC1 is oriented so higher = higher inflammatory burden, so a positive beta
# here means higher burden relates to a higher value of that outcome.
# =============================================================================

source(here::here("nhanes_inflammation_project", "R", "00_config.R"))
source(here::here("nhanes_inflammation_project", "R", "12_theme_publication.R"))

d <- read.csv(here::here("nhanes_inflammation_project", "results", "tables", "revision_pc1_nowbc_models.csv"))

OUTCOME_LAB <- c(HbA1c = "HbA1c (%)", FastingGlu = "Fasting glucose (mg/dL)",
                 HDL = "HDL (mg/dL)", Triglycerides = "Triglycerides (mg/dL)",
                 SBP = "Systolic BP (mmHg)", DBP = "Diastolic BP (mmHg)",
                 BMI = "BMI (kg/m2)", Waist = "Waist (cm)")
OUTCOME_ORDER <- c("HbA1c", "FastingGlu", "HDL", "Triglycerides", "SBP", "DBP", "BMI", "Waist")
d$outcome_lab <- factor(OUTCOME_LAB[d$outcome], levels = OUTCOME_LAB[OUTCOME_ORDER])

p <- ggplot(d, aes(x = estimate, y = 0)) +
  geom_vline(xintercept = 0, colour = INK_MUTED, linewidth = LINE_REF, linetype = "22") +
  geom_errorbarh(aes(xmin = conf.low, xmax = conf.high), height = 0,
                  linewidth = LINE_MAIN, colour = COL_SINGLE) +
  geom_point(size = PT_SIZE_LARGE, stroke = 0, colour = COL_SINGLE) +
  facet_wrap(~outcome_lab, scales = "free_x", ncol = 2) +
  scale_y_continuous(breaks = NULL, limits = c(-1, 1)) +
  labs(x = "Beta per 1-unit increase in PC1 (higher inflammatory burden), 95% CI, BMI-adjusted",
       y = NULL) +
  theme_pub(grid = "none") +
  theme(
    panel.spacing = unit(4, "mm"),
    strip.text = element_text(hjust = 0)
  )

save_pub(p, stem = "Figure_Aim3_forest", width_mm = MM_2COL, height_mm = 130)
cat("Figure 3 (PC1, no WBC, vs cardiometabolic outcomes) done.\n")
