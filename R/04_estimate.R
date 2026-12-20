# =====================================================================
# 04_estimate.R: TWFE benchmark, Callaway-Sant'Anna, Sun-Abraham,
# headline table. Every model runs unconditional and pine-adjusted.
# =====================================================================
source("R/00_setup.R")
library(fixest); library(did); library(ggplot2)
panel <- read_parquet(file.path(DIR$clean, "panel_main.parquet"))

# ---- 1. Static TWFE: benchmark only (staggered timing can give negative weights)
# Pine share is fixed within a cell, so cell effects absorb its level; it enters
# as pine x year, allowing logging trends to differ by pine share.
twfe0 <- feols(cut_share ~ treated | cell_id + year, data = panel, cluster = ~block)
twfe1 <- feols(cut_share ~ treated + i(year, pine01, ref = 2005) | cell_id + year,
               data = panel, cluster = ~block)

# ---- 2. Callaway-Sant'Anna on a thinned control group (see thin()) ---------
pt  <- thin(panel)
cs0 <- cs_fit(pt)                 # unconditional
cs1 <- cs_fit(pt, ~ pine01)       # doubly robust, adjusted for 2001 pine share
summary(cs0)                      # includes the pre-trend test p-value

# "dynamic" = event-study plot; "group" = headline (cohort-size weights);
# "simple" tilts to early cohorts (weights by post-years), so it is a check.
# Full window: every event time the data allow, -17 (2018 cohort, 2001) to +12
# (2006 cohort, 2018). The outer event times rest on one or two cohorts, so
# expect wide bands there. E_WIN narrows the plot without touching anything else.
E_WIN <- c(-Inf, Inf)
es0 <- agg_cs(cs0, type = "dynamic", min_e = E_WIN[1], max_e = E_WIN[2], na.rm = TRUE)
es1 <- agg_cs(cs1, type = "dynamic", min_e = E_WIN[1], max_e = E_WIN[2], na.rm = TRUE)
ggsave(file.path(DIR$fig, "es_cs_uncond.png"),
       ggdid(es0) + ggtitle("Callaway-Sant'Anna event study (all cohorts), unadjusted"),
       width = 7, height = 4)
ggsave(file.path(DIR$fig, "es_cs_pine.png"),
       ggdid(es1) + ggtitle("Callaway-Sant'Anna event study (all cohorts), pine-adjusted"),
       width = 7, height = 4)
att0    <- agg_cs(cs0, type = "group",  na.rm = TRUE)
att1    <- agg_cs(cs1, type = "group",  na.rm = TRUE)
simple0 <- agg_cs(cs0, type = "simple", na.rm = TRUE)

# ---- 3. Sun-Abraham: the same idea as one regression, a second check --------
# With anticipation the last clean pre-period is -(1 + anticipation), so that
# is the reference; event times in the anticipation window get their own
# coefficients and stay out of the ATT (which averages event times >= 0).
SA_REF <- -(1 + P$anticipation)
sa0 <- feols(cut_share ~ sunab(cohort_sa, year, ref.p = SA_REF) | cell_id + year,
             data = panel, cluster = ~block)
sa1 <- feols(cut_share ~ sunab(cohort_sa, year, ref.p = SA_REF) + i(year, pine01, ref = 2005) |
               cell_id + year, data = panel, cluster = ~block)
png(file.path(DIR$fig, "es_sunab.png"), width = 1400, height = 800, res = 150)
iplot(list(sa0, sa1), i.select = 1,   # plot the sunab terms, not pine x year
      main = "Sun-Abraham: unconditional vs pine-adjusted")
dev.off()

# ---- 4. Headline table ------------------------------------------------------
headline <- bind_rows(
  tibble(spec = "TWFE",               est = coef(twfe0)[["treated"]], se = se(twfe0)[["treated"]]),
  tibble(spec = "TWFE + pine",        est = coef(twfe1)[["treated"]], se = se(twfe1)[["treated"]]),
  tibble(spec = "Sun-Abraham",        est = sa_att(sa0)[["est"]],     se = sa_att(sa0)[["se"]]),
  tibble(spec = "Sun-Abraham + pine", est = sa_att(sa1)[["est"]],     se = sa_att(sa1)[["se"]]),
  tibble(spec = "CS group",           est = att0$overall.att,         se = att0$overall.se),
  tibble(spec = "CS group + pine",    est = att1$overall.att,         se = att1$overall.se),
  tibble(spec = "CS simple",          est = simple0$overall.att,      se = simple0$overall.se))
print(headline)
write.csv(headline, file.path(DIR$tab, "headline.csv"), row.names = FALSE)
saveRDS(list(twfe0 = twfe0, twfe1 = twfe1, cs0 = cs0, cs1 = cs1, es0 = es0, es1 = es1,
             sa0 = sa0, sa1 = sa1), file.path(DIR$clean, "models_main.rds"))


# =====================================================================
# 5. COHORT-LEVEL FIGURES
# Uses the models estimated above; no new estimation.
# =====================================================================

# Cohort labels with cell counts, shared by both figures below
n_lab <- panel |> filter(cohort > 0) |> distinct(cell_id, cohort) |> count(cohort) |>
  mutate(lab = sprintf("Cohort %d (%d cells)", cohort, n))

# ---- 5a. Raw trends: average cut share by calendar year -----------------------
# One panel per cohort: that cohort's cells against the never-treated controls,
# dashed line where treatment starts. The direct visual check of parallel
# trends: before the line the two series should move together (a constant gap
# is fine; a changing gap is not).
never   <- panel |> filter(cohort == 0) |> group_by(year) |>
  summarise(cut = mean(cut_share), .groups = "drop")
raw <- bind_rows(
  panel |> filter(cohort > 0) |> group_by(cohort, year) |>
    summarise(cut = mean(cut_share), .groups = "drop") |> mutate(group = "Treated cohort"),
  tidyr::crossing(cohort = n_lab$cohort, never) |> mutate(group = "Never treated")) |>
  left_join(n_lab, by = "cohort")
p_raw <- ggplot(raw, aes(year, cut, colour = group)) +
  geom_line() + geom_point(size = 0.8) +
  geom_vline(aes(xintercept = cohort - 0.5), linetype = "dashed", colour = "grey40") +
  facet_wrap(~ lab, ncol = 3) +
  scale_colour_manual(values = c("Treated cohort" = "red3", "Never treated" = "forestgreen")) +
  labs(title = "Raw trends: mean share of cell harvested, by cohort vs never-treated",
       x = NULL, y = "Mean cut share", colour = NULL) +
  theme_bw() + theme(legend.position = "bottom")
ggsave(file.path(DIR$fig, "raw_trends_by_cohort.png"), p_raw, width = 11, height = 9)

# ---- 5b. Event study for each cohort (Callaway-Sant'Anna ATT(g,t)) -------------
# Each point: cohort g's change in logging since g-1 minus the never-treated
# cells' change over the same years. Points before the dashed line are that
# cohort's own pre-trend test. Simultaneous 95% bands when did reports a
# critical value, pointwise otherwise.
cohort_tab <- function(cs) {
  crit <- if (!is.null(cs$c) && is.finite(cs$c)) cs$c else 1.96
  tibble(cohort = cs$group, year = cs$t, att = cs$att, se = cs$se) |>
    left_join(n_lab, by = "cohort") |>
    mutate(lo = att - crit * se, hi = att + crit * se,
           period = ifelse(year < cohort, "Pre", "Post"))
}
d_cs0 <- cohort_tab(cs0)
d_cs1 <- cohort_tab(cs1)

# One vertical scale for every panel in both figures, so cohorts can be compared
# directly: the full range of point estimates, widened to the 2nd-98th
# percentile of band ends. The few very wide bands of the smallest cohorts
# (2011, 2013, 2014) are cut at the panel edge instead of squeezing the rest.
d_both <- bind_rows(d_cs0, d_cs1)
Y_LIM  <- range(d_both$att,
                quantile(c(d_both$lo, d_both$hi), c(0.02, 0.98), na.rm = TRUE),
                na.rm = TRUE)

cohort_es <- function(d, title) {
  ggplot(d, aes(year, att, colour = period)) +
    geom_hline(yintercept = 0) +
    geom_vline(aes(xintercept = cohort - 0.5), linetype = "dashed", colour = "grey40") +
    geom_errorbar(aes(ymin = lo, ymax = hi), width = 0.3, na.rm = TRUE) +
    geom_point(size = 1.2) +
    facet_wrap(~ lab, ncol = 3) +
    coord_cartesian(ylim = Y_LIM) +
    scale_colour_manual(values = c(Pre = "grey35", Post = "red3")) +
    labs(title = title,
         subtitle = "Same vertical scale in every panel; bands extending beyond it are cut at the panel edge",
         x = NULL, y = "ATT(g, t), cut share", colour = NULL) +
    theme_bw() + theme(legend.position = "bottom")
}
ggsave(file.path(DIR$fig, "es_cs_by_cohort_uncond.png"),
       cohort_es(d_cs0, "Callaway-Sant'Anna by cohort, unadjusted"), width = 11, height = 9)
ggsave(file.path(DIR$fig, "es_cs_by_cohort_pine.png"),
       cohort_es(d_cs1, "Callaway-Sant'Anna by cohort, pine-adjusted (doubly robust)"),
       width = 11, height = 9)
