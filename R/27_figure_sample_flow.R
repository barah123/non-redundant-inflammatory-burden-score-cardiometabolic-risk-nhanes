# =============================================================================
# 17_figure_sample_flow.R
# S2 Fig: participant flow diagram for the pooled analytic sample. The
# eligibility funnel in Methods was reported only as text; this traces the
# exact same sequential exclusions (age 20+ -> day-1 DII -> hsCRP -> complete
# CBC) and confirms the terminal n matches the reported analytic sample
# (16,319) exactly -- see the inline counts below, computed directly from the
# raw per-cycle files rather than re-derived from the already-pooled dataset.
# =============================================================================

source(here::here("nhanes_inflammation_project", "R", "00_config.R"))
source(here::here("nhanes_inflammation_project", "R", "12_theme_publication.R"))
suppressPackageStartupMessages(library(tidyr))

read_rp <- function(path) arrow::read_parquet(ensure_downloaded(path))

flow_cycle <- function(cycle_name) {
  cfg <- CYCLES[[cycle_name]]
  get <- function(field) read_rp(cfg[[field]])

  demo_raw <- get("demo")
  n_total <- nrow(demo_raw)
  demo_adult <- demo_raw %>% filter(RIDAGEYR >= 20)
  n_adult <- nrow(demo_adult)

  dii <- get("dii") %>% filter(RECALL == "day1", !is.na(DII_ALL)) %>% distinct(SEQN)
  step_dii <- demo_adult %>% inner_join(dii, by = "SEQN")
  n_dii <- nrow(step_dii)

  hscrp <- get("hscrp") %>% filter(!is.na(LBXHSCRP)) %>% distinct(SEQN)
  step_hscrp <- step_dii %>% inner_join(hscrp, by = "SEQN")
  n_hscrp <- nrow(step_hscrp)

  cbc <- get("cbc") %>%
    filter(if_all(c(LBXWBCSI, LBDNENO, LBDLYMNO, LBDMONO, LBXPLTSI), ~ !is.na(.x))) %>%
    distinct(SEQN)
  step_cbc <- step_hscrp %>% inner_join(cbc, by = "SEQN")
  n_cbc <- nrow(step_cbc)

  data.frame(cycle = cycle_name, n_total = n_total, n_adult = n_adult,
             n_dii = n_dii, n_hscrp = n_hscrp, n_cbc = n_cbc)
}

flow <- bind_rows(lapply(names(CYCLES), flow_cycle))
tot <- colSums(flow[, -1])
cat("Per-cycle funnel:\n"); print(flow)
cat("\nPooled funnel:\n"); print(tot)
stopifnot(tot[["n_cbc"]] == 16319)  # must match the reported analytic sample exactly

by_cycle_txt <- paste(sprintf("%s: n=%s", flow$cycle, format(flow$n_cbc, big.mark = ",")),
                       collapse = "; ")

# PC1 (the inflammatory-burden component used in Aim 2/3) additionally
# excludes the 12 participants with white blood cell count above 20 x 10^3
# cells/uL from the final pooled sample (see Methods, Inflammatory biomarker
# structure); this is a separate, later step from the eligibility funnel
# above, so it gets its own box rather than being folded into box 6.
n_wbc_excl <- 12L
n_pc1 <- tot[["n_cbc"]] - n_wbc_excl

boxes <- tibble::tibble(
  step = 1:7,
  label = c(
    sprintf("NHANES 2015-2016 + 2017-March 2020 + 2021-2023\nall participants, all ages\nN = %s",
            format(tot[["n_total"]], big.mark = ",")),
    sprintf("Aged 20 years or older\nN = %s", format(tot[["n_adult"]], big.mark = ",")),
    sprintf("Completed day-1 dietary recall with\nnon-missing Dietary Inflammatory Index\nN = %s",
            format(tot[["n_dii"]], big.mark = ",")),
    sprintf("Measured high-sensitivity\nC-reactive protein\nN = %s", format(tot[["n_hscrp"]], big.mark = ",")),
    sprintf("Complete blood count (white blood cell,\nneutrophil, lymphocyte, monocyte, platelet)\nN = %s",
            format(tot[["n_cbc"]], big.mark = ",")),
    sprintf("Final pooled analytic sample\nN = %s\n(%s)", format(tot[["n_cbc"]], big.mark = ","), by_cycle_txt),
    sprintf("PC1 analytic sample\n(Aim 2/3 principal component\nand clustering analyses)\nN = %s",
            format(n_pc1, big.mark = ","))
  ),
  excl_label = c(
    NA,
    sprintf("Excluded: younger than 20 years\nn = %s", format(tot[["n_total"]] - tot[["n_adult"]], big.mark = ",")),
    sprintf("Excluded: no day-1 recall or\nmissing DII score\nn = %s", format(tot[["n_adult"]] - tot[["n_dii"]], big.mark = ",")),
    sprintf("Excluded: hsCRP not measured\nn = %s", format(tot[["n_dii"]] - tot[["n_hscrp"]], big.mark = ",")),
    sprintf("Excluded: incomplete CBC\nn = %s", format(tot[["n_hscrp"]] - tot[["n_cbc"]], big.mark = ",")),
    NA,
    sprintf("Excluded: white blood cell count\nabove 20 x 10^3 cells/uL\nn = %s", n_wbc_excl)
  )
)

BOX_W <- 8.2; BOX_H <- 1.15; GAP <- 0.55; X_MAIN <- 0; X_EXCL <- 6.8
y_top <- function(i) -( (i - 1) * (BOX_H + GAP) )

main_rect <- function(i) {
  data.frame(xmin = X_MAIN - BOX_W / 2, xmax = X_MAIN + BOX_W / 2,
             ymin = y_top(i) - BOX_H / 2, ymax = y_top(i) + BOX_H / 2, step = i)
}
excl_rect <- function(i) {
  data.frame(xmin = X_EXCL - BOX_W / 2, xmax = X_EXCL + BOX_W / 2,
             ymin = y_top(i) - BOX_H / 2, ymax = y_top(i) + BOX_H / 2, step = i)
}

n_steps <- 7
rects <- do.call(rbind, lapply(1:n_steps, main_rect))
excl_steps <- which(!is.na(boxes$excl_label))
excl_rects <- do.call(rbind, lapply(excl_steps, excl_rect))

arrows <- data.frame(x = X_MAIN, xend = X_MAIN,
                      y = sapply(1:(n_steps - 1), function(i) y_top(i) - BOX_H / 2),
                      yend = sapply(2:n_steps, function(i) y_top(i) + BOX_H / 2))
side_segs <- data.frame(x = X_MAIN + BOX_W / 2, xend = X_EXCL - BOX_W / 2,
                         y = sapply(excl_steps, function(i) y_top(i)),
                         yend = sapply(excl_steps, function(i) y_top(i)))

p <- ggplot() +
  geom_segment(data = arrows, aes(x = x, y = y, xend = xend, yend = yend),
               colour = INK_AXIS, linewidth = LINE_REF,
               arrow = arrow(length = unit(1.6, "mm"), type = "closed")) +
  geom_segment(data = side_segs, aes(x = x, y = y, xend = xend, yend = yend),
               colour = INK_MUTED, linewidth = LINE_REF, linetype = "22",
               arrow = arrow(length = unit(1.6, "mm"), type = "closed")) +
  geom_rect(data = rects, aes(xmin = xmin, xmax = xmax, ymin = ymin, ymax = ymax),
            fill = SURFACE, colour = INK_AXIS, linewidth = LINE_MAIN) +
  geom_rect(data = excl_rects, aes(xmin = xmin, xmax = xmax, ymin = ymin, ymax = ymax),
            fill = SEQ_LOW, colour = INK_MUTED, linewidth = LINE_REF) +
  geom_text(data = boxes, aes(x = X_MAIN, y = y_top(step), label = label),
            size = (PT_ANNOT - 0.3) / .pt, family = FONT_FAMILY, colour = INK_PRIMARY, lineheight = 0.95) +
  geom_text(data = boxes[!is.na(boxes$excl_label), ],
            aes(x = X_EXCL, y = y_top(step), label = excl_label),
            size = (PT_ANNOT - 0.8) / .pt, family = FONT_FAMILY, colour = INK_SECONDARY, lineheight = 0.95) +
  coord_cartesian(xlim = c(X_MAIN - BOX_W / 2 - 0.3, X_EXCL + BOX_W / 2 + 0.3),
                   ylim = c(y_top(n_steps) - BOX_H / 2 - 0.3, y_top(1) + BOX_H / 2 + 0.3)) +
  theme_void(base_family = FONT_FAMILY)

save_pub(p, stem = "Figure_S2_sample_flow", width_mm = MM_2COL, height_mm = 185)
cat("S2 Fig (participant flow diagram) done.\n")
