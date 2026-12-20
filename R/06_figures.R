# =====================================================================
# 06_figures.R: redraws every paper figure in one uniform style.
# No estimation: reads the panel and the models saved by 04_estimate.R.
# Writes to output/<run>/figures/paper/, leaving 04's figures untouched.
# Every outcome is rescaled to percentage points (x 100) to match the tables.
# Run from the project root after 04:  Rscript R/06_figures.R
# =====================================================================
source("R/00_setup.R")
library(ggplot2); library(fixest)

panel <- read_parquet(file.path(DIR$clean, "panel_main.parquet"))
m     <- readRDS(file.path(DIR$clean, "models_main.rds"))
FIG   <- file.path(DIR$fig, "paper")
dir.create(FIG, recursive = TRUE, showWarnings = FALSE)

# ---- Shared style -------------------------------------------------------------
# Serif text to match the LaTeX body, light grid, no embedded titles (the LaTeX
# caption carries the title), legend below the plot.
theme_paper <- function(base = 11) {
  theme_bw(base_size = base, base_family = "serif") +
    theme(panel.grid.minor = element_blank(),
          panel.grid.major = element_line(colour = "grey92"),
          strip.background = element_rect(fill = "grey95", colour = "grey70"),
          legend.position  = "bottom",
          legend.title     = element_blank(),
          plot.title       = element_blank())
}
# One palette for all figures
COL <- c("Pre-treatment"   = "grey40",
         "Anticipation"    = "#E08214",
         "Post-treatment"  = "#B2182B",
         "Treated cohort"  = "#B2182B",
         "Never treated"   = "grey35",
         "Unadjusted"      = "grey30",
         "Pine-adjusted"   = "#B2182B")
save_fig <- function(p, name, w = 6.5, h = 3.8)
  ggsave(file.path(FIG, name), p, width = w, height = h, dpi = 300)

# Axis titles, written once so every figure says the same thing
Y_EFFECT <- "Effect on share of cell harvested\n(percentage points per year)"
X_EVENT  <- "Years since the cohort year (event time)"
REF_E    <- -(1 + P$anticipation)          # reference period, -2
phase_of <- function(e) factor(ifelse(e <= REF_E, "Pre-treatment",
                               ifelse(e < 0, "Anticipation", "Post-treatment")),
                               levels = c("Pre-treatment", "Anticipation", "Post-treatment"))

# ---- 1. Callaway-Sant'Anna event studies (aggregated over cohorts) -------------
# Points: ATT(e), the average effect e years after the cohort year. Bars: 95%
# simultaneous bands from did's bootstrap (critical value crit.val.egt), so
# all event times are covered jointly. The reference period has no band.
es_tab <- function(es) {
  crit <- if (length(es$crit.val.egt) && is.finite(es$crit.val.egt)) es$crit.val.egt else 1.96
  tibble(e = es$egt, att = 100 * es$att.egt, se = 100 * es$se.egt) |>
    mutate(lo = att - crit * se, hi = att + crit * se, phase = phase_of(e))
}
es_plot <- function(d) {
  ggplot(d, aes(e, att, colour = phase)) +
    geom_hline(yintercept = 0, linewidth = 0.4) +
    geom_vline(xintercept = REF_E + 0.5, linetype = "dashed", colour = "grey50") +
    geom_errorbar(aes(ymin = lo, ymax = hi), width = 0.25, na.rm = TRUE) +
    geom_point(size = 1.6) +
    scale_colour_manual(values = COL) +
    scale_x_continuous(breaks = seq(-16, 12, by = 2)) +
    labs(x = X_EVENT, y = Y_EFFECT) +
    theme_paper()
}
save_fig(es_plot(es_tab(m$es1)), "es_cs_pine.png")
save_fig(es_plot(es_tab(m$es0)), "es_cs_uncond.png")

# ---- 2. Sun-Abraham event study, unadjusted vs pine-adjusted ------------------
# Coefficients named "year::<e>" are the sunab event-time terms; the pine x year
# terms ("year::<year>:pine01") are excluded by the pattern. Pointwise 95%
# intervals from block-clustered standard errors. Reference period set to 0.
sa_tab <- function(fit, label) {
  ct <- coeftable(fit)
  ct <- ct[grepl("^year::-?[0-9]+$", rownames(ct)), , drop = FALSE]
  stopifnot("no sunab event-time coefficients found" = nrow(ct) > 0)
  tibble(e = as.numeric(sub("year::", "", rownames(ct))),
         att = 100 * ct[, 1], se = 100 * ct[, 2]) |>
    bind_rows(tibble(e = REF_E, att = 0, se = NA_real_)) |>
    mutate(lo = att - 1.96 * se, hi = att + 1.96 * se, model = label)
}
d_sa <- bind_rows(sa_tab(m$sa0, "Unadjusted"), sa_tab(m$sa1, "Pine-adjusted")) |>
  mutate(model = factor(model, levels = c("Unadjusted", "Pine-adjusted")))
dodge <- position_dodge(width = 0.45)
p_sa <- ggplot(d_sa, aes(e, att, colour = model)) +
  geom_hline(yintercept = 0, linewidth = 0.4) +
  geom_vline(xintercept = REF_E + 0.5, linetype = "dashed", colour = "grey50") +
  geom_errorbar(aes(ymin = lo, ymax = hi), width = 0.25, position = dodge, na.rm = TRUE) +
  geom_point(size = 1.4, position = dodge) +
  scale_colour_manual(values = COL) +
  scale_x_continuous(breaks = seq(-16, 12, by = 2)) +
  labs(x = X_EVENT, y = Y_EFFECT) +
  theme_paper()
save_fig(p_sa, "es_sunab.png")

# ---- 3. Raw trends by cohort --------------------------------------------------
n_lab <- panel |> filter(cohort > 0) |> distinct(cell_id, cohort) |> count(cohort) |>
  mutate(lab = sprintf("Cohort %d (%s cells)", cohort, prettyNum(n, big.mark = ",")))
never <- panel |> filter(cohort == 0) |> group_by(year) |>
  summarise(cut = 100 * mean(cut_share), .groups = "drop")
raw <- bind_rows(
  panel |> filter(cohort > 0) |> group_by(cohort, year) |>
    summarise(cut = 100 * mean(cut_share), .groups = "drop") |>
    mutate(group = "Treated cohort"),
  tidyr::crossing(cohort = n_lab$cohort, never) |> mutate(group = "Never treated")) |>
  left_join(n_lab, by = "cohort")
p_raw <- ggplot(raw, aes(year, cut, colour = group)) +
  geom_vline(aes(xintercept = cohort - 0.5), linetype = "dashed", colour = "grey50") +
  geom_line(linewidth = 0.5) + geom_point(size = 0.7) +
  facet_wrap(~ lab, ncol = 3) +
  scale_colour_manual(values = COL) +
  scale_x_continuous(breaks = seq(2002, 2018, by = 4)) +
  labs(x = "Year", y = "Mean share of cell harvested (percent per year)") +
  theme_paper(10)
save_fig(p_raw, "raw_trends_by_cohort.png", w = 7.5, h = 8)

# ---- 4. Callaway-Sant'Anna by cohort, unadjusted and pine-adjusted ------------
# ATT(g, t) for each cohort against calendar year. Same vertical scale in all
# panels of both figures, wide enough to show every band in full: no band is
# cut, so the small cohorts' imprecision stays visible.
cohort_tab <- function(cs) {
  crit <- if (length(cs$c) && is.finite(cs$c)) cs$c else 1.96
  tibble(cohort = cs$group, year = cs$t, att = 100 * cs$att, se = 100 * cs$se) |>
    left_join(n_lab, by = "cohort") |>
    mutate(lo = att - crit * se, hi = att + crit * se,
           phase = phase_of(year - cohort))
}
d_c0 <- cohort_tab(m$cs0); d_c1 <- cohort_tab(m$cs1)
d_all <- bind_rows(d_c0, d_c1)
Y_LIM <- range(d_all$att, d_all$lo, d_all$hi, na.rm = TRUE)
cohort_plot <- function(d) {
  ggplot(d, aes(year, att, colour = phase)) +
    geom_hline(yintercept = 0, linewidth = 0.4) +
    geom_vline(aes(xintercept = cohort + REF_E + 0.5), linetype = "dashed", colour = "grey50") +
    geom_errorbar(aes(ymin = lo, ymax = hi), width = 0.3, na.rm = TRUE) +
    geom_point(size = 1) +
    facet_wrap(~ lab, ncol = 3) +
    coord_cartesian(ylim = Y_LIM) +
    scale_colour_manual(values = COL) +
    scale_x_continuous(breaks = seq(2002, 2018, by = 4)) +
    labs(x = "Year", y = Y_EFFECT) +
    theme_paper(10)
}
save_fig(cohort_plot(d_c0), "es_cs_by_cohort_uncond.png", w = 7.5, h = 8)
save_fig(cohort_plot(d_c1), "es_cs_by_cohort_pine.png",   w = 7.5, h = 8)

message("Figures written to ", FIG)
