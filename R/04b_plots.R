# =====================================================================
# 04b_plots.R: cohort-level figures from the models saved by 04.
# Runs in seconds: it reads saved results and re-estimates nothing.
# Also called at the end of 04_estimate.R.
# =====================================================================
source("R/00_setup.R")
library(did); library(ggplot2)
panel <- read_parquet(file.path(DIR$clean, "panel_main.parquet"))
m     <- readRDS(file.path(DIR$clean, "models_main.rds"))

# ---- 1. Raw trends: average cut share by calendar year -----------------------
# One panel per cohort: that cohort's cells against the never-treated controls,
# with a dashed line where treatment starts. This is the direct visual check of
# parallel trends: before the line, the two series should move together (a
# constant gap is fine; a changing gap is not).
never  <- panel |> filter(cohort == 0) |> group_by(year) |>
  summarise(cut = mean(cut_share), .groups = "drop")
cohorts <- sort(unique(panel$cohort[panel$cohort > 0]))
raw <- bind_rows(
  panel |> filter(cohort > 0) |> group_by(cohort, year) |>
    summarise(cut = mean(cut_share), .groups = "drop") |> mutate(group = "Treated cohort"),
  tidyr::crossing(cohort = cohorts, never) |> mutate(group = "Never treated"))
n_lab <- panel |> filter(cohort > 0) |> distinct(cell_id, cohort) |> count(cohort) |>
  mutate(lab = sprintf("Cohort %d (%d cells)", cohort, n))
raw <- left_join(raw, n_lab, by = "cohort")

p_raw <- ggplot(raw, aes(year, cut, colour = group)) +
  geom_line() + geom_point(size = 0.8) +
  geom_vline(aes(xintercept = cohort - 0.5), linetype = "dashed", colour = "grey40") +
  facet_wrap(~ lab, ncol = 3) +
  scale_colour_manual(values = c("Treated cohort" = "red3", "Never treated" = "forestgreen")) +
  labs(title = "Raw trends: mean share of cell harvested, by cohort vs never-treated",
       x = NULL, y = "Mean cut share", colour = NULL) +
  theme_bw() + theme(legend.position = "bottom")
ggsave(file.path(DIR$fig, "raw_trends_by_cohort.png"), p_raw, width = 11, height = 9)

# ---- 2. Event study for each cohort (Callaway-Sant'Anna ATT(g,t)) -------------
# Each point: cohort g's change in logging since g-1, minus the never-treated
# cells' change over the same years. Points before the dashed line are that
# cohort's own pre-trend test. Bands are simultaneous 95% bands when did
# reports a critical value, pointwise otherwise.
cohort_es <- function(cs, title) {
  crit <- if (!is.null(cs$c) && is.finite(cs$c)) cs$c else 1.96
  d <- tibble(cohort = cs$group, year = cs$t, att = cs$att, se = cs$se) |>
    left_join(n_lab, by = "cohort") |>
    mutate(lo = att - crit * se, hi = att + crit * se,
           period = ifelse(year < cohort, "Pre", "Post"))
  ggplot(d, aes(year, att, colour = period)) +
    geom_hline(yintercept = 0) +
    geom_vline(aes(xintercept = cohort - 0.5), linetype = "dashed", colour = "grey40") +
    geom_errorbar(aes(ymin = lo, ymax = hi), width = 0.3, na.rm = TRUE) +
    geom_point(size = 1.2) +
    facet_wrap(~ lab, ncol = 3, scales = "free_y") +
    scale_colour_manual(values = c(Pre = "grey35", Post = "red3")) +
    labs(title = title, x = NULL, y = "ATT(g, t), cut share", colour = NULL) +
    theme_bw() + theme(legend.position = "bottom")
}
ggsave(file.path(DIR$fig, "es_cs_by_cohort_uncond.png"),
       cohort_es(m$cs0, "Callaway-Sant'Anna by cohort, unadjusted"), width = 11, height = 9)
ggsave(file.path(DIR$fig, "es_cs_by_cohort_pine.png"),
       cohort_es(m$cs1, "Callaway-Sant'Anna by cohort, pine-adjusted (doubly robust)"),
       width = 11, height = 9)

# ---- 3. The aggregated event studies again, with titles that say what they are
ggsave(file.path(DIR$fig, "es_cs_uncond.png"),
       ggdid(m$es0) + ggtitle("Callaway-Sant'Anna event study (all cohorts), unadjusted"),
       width = 7, height = 4)
ggsave(file.path(DIR$fig, "es_cs_pine.png"),
       ggdid(m$es1) + ggtitle("Callaway-Sant'Anna event study (all cohorts), pine-adjusted"),
       width = 7, height = 4)
