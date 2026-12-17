# =====================================================================
# 03b_diagnostics.R: what drives the pre-trend?
# Re-estimates the cohort event studies (Callaway-Sant'Anna) under runs that
# each change ONE setting from the current main specification (run 0), and
# saves them side by side so the runs can be compared.
#
# A decision tool, not part of the main chain (02 -> 03 -> 04 -> 05): it
# overwrites nothing there and needs only the outputs of 02 and 03. Every
# run of this script writes to its own dated folder, so earlier results are
# kept. Expect it to take a while: one Callaway-Sant'Anna fit per run.
# =====================================================================
source("R/00_setup.R")
library(did); library(ggplot2)
wide <- read_parquet(file.path(DIR$clean, "cells_wide.parquet"))

DIAG <- file.path("output", out, "diagnostics", format(Sys.time(), "%Y-%m-%d_%H%M"))
dir.create(DIAG, recursive = TRUE, showWarnings = FALSE)

# ---- 1. The runs ----------------------------------------------------------
# Each entry lists only what differs from the main specification in 00_setup.R.
# Runs 0-4 are unadjusted. The pine runs (5a-5d) test whether the shrinking of
# the pre-trend under pine adjustment is real: 5a is the main pine-adjusted
# spec (doubly robust) as their reference; 5b uses only the outcome model,
# 5c only the reweighting, 5d the doubly robust estimator after trimming cells
# with extreme propensity scores (where a few controls would get huge weights).
runs <- list(
  "0_baseline"      = list(),
  "1_symmetric"     = list(pre_rule = "symmetric"),
  # Neighbourhood rule at three radii: 2 km (land within 1-2 km of roads counts
  # as accessible in BC's State of the Forest access indicator), 5 and 10 km.
  "2a_nbhd_2km"     = list(sample_rule = "neighbourhood", nbhd_km = 2),
  "2b_nbhd_5km"     = list(sample_rule = "neighbourhood", nbhd_km = 5),
  "2c_nbhd_10km"    = list(sample_rule = "neighbourhood", nbhd_km = 10),
  "3_anticipation"  = list(anticipation = 1),
  "4_notyettreated" = list(control_group = "notyettreated"),
  "5a_pine_dr"      = list(xf = ~ pine01, est_method = "dr"),
  "5b_pine_reg"     = list(xf = ~ pine01, est_method = "reg"),
  "5c_pine_ipw"     = list(xf = ~ pine01, est_method = "ipw"),
  "5d_pine_trimmed" = list(xf = ~ pine01, est_method = "dr", trim = TRUE),
  # 2 km neighbourhood rule combined with 1, 2 and 3 years of anticipation.
  # 1 year follows the aerial-survey recording lag (Wulder et al. 2006, 2009);
  # 2 and 3 years test how much earlier firms responded.
  "6a_nbhd2_ant1"   = list(sample_rule = "neighbourhood", nbhd_km = 2, anticipation = 1),
  "6b_nbhd2_ant2"   = list(sample_rule = "neighbourhood", nbhd_km = 2, anticipation = 2),
  "6c_nbhd2_ant3"   = list(sample_rule = "neighbourhood", nbhd_km = 2, anticipation = 3)
)

# Which runs to execute this time. NULL = all of them. Runs left out stay
# defined above; their earlier results stay in their own dated folders.
RUN_ONLY <- c("2a_nbhd_2km", "6a_nbhd2_ant1", "6b_nbhd2_ant2", "6c_nbhd2_ant3")
if (!is.null(RUN_ONLY)) {
  stopifnot(all(RUN_ONLY %in% names(runs)))
  runs <- runs[RUN_ONLY]
}

# ---- 2. Helpers -------------------------------------------------------------
# A run's value for a setting, or the main specification's value if unchanged
setting <- function(r, k, default) if (is.null(r[[k]])) default else r[[k]]

# Propensity-score trimming (Crump et al. 2009): keep cells whose estimated
# probability of ever being treated, given pine share, lies in [0.1, 0.9].
# Narrows the estimand to cells with comparable counterparts in both groups.
trim_ps <- function(panel, lo = 0.1, hi = 0.9) {
  cl <- distinct(panel, cell_id, cohort, pine01) |> mutate(d = as.integer(cohort > 0))
  ps <- fitted(glm(d ~ pine01, family = binomial, data = cl))
  filter(panel, cell_id %in% cl$cell_id[ps >= lo & ps <= hi])
}

# Raw trends for one run's sample: mean cut share by calendar year for each
# cohort, against that run's comparison group (never-treated cells, or for
# not-yet-treated runs, cells of other cohorts not yet treated in that year plus
# never-treated cells). Panel labels carry the run's cohort sizes.
raw_trends <- function(d, ctrl = "nevertreated") {
  n_lab <- d |> filter(cohort > 0) |> distinct(cell_id, cohort) |> count(cohort) |>
    mutate(lab = sprintf("Cohort %d (%d cells)", cohort, n))
  treat <- d |> filter(cohort > 0) |> group_by(cohort, year) |>
    summarise(cut = mean(cut_share), .groups = "drop") |> mutate(group = "Treated cohort")
  if (ctrl == "notyettreated") {
    comp <- map_dfr(n_lab$cohort, function(g)
      d |> filter(cohort != g, cohort == 0 | year < cohort) |> group_by(year) |>
        summarise(cut = mean(cut_share), .groups = "drop") |> mutate(cohort = g))
    comp$group <- "Not yet treated"
  } else {
    nv   <- d |> filter(cohort == 0) |> group_by(year) |>
      summarise(cut = mean(cut_share), .groups = "drop")
    comp <- tidyr::crossing(cohort = n_lab$cohort, nv) |> mutate(group = "Never treated")
  }
  bind_rows(treat, comp) |> inner_join(n_lab, by = "cohort")
}

# Neighbourhood logging, computed once per radius from the 1 km layers on disk.
nb_cache <- list()
get_nb <- function(km) {
  k <- as.character(km)
  if (is.null(nb_cache[[k]])) nb_cache[[k]] <<- nbhd_cut(wide, km)
  nb_cache[[k]]
}

# Runs that share the same sample rules (and radius) share one panel, built once.
panels <- list()
get_panel <- function(r) {
  pr  <- setting(r, "pre_rule", P$pre_rule)
  sr  <- setting(r, "sample_rule", P$sample_rule)
  km  <- setting(r, "nbhd_km", P$nbhd_km)
  key <- if (sr == "neighbourhood") paste(pr, sr, km) else paste(pr, sr)
  if (is.null(panels[[key]]))
    panels[[key]] <<- build_panel(wide, pre_rule = pr, sample_rule = sr,
                                  nbhd = if (sr == "neighbourhood") get_nb(km))$panel
  panels[[key]]
}

# ---- 3. Estimate every run ------------------------------------------------------
# For each run: the cohort-by-year betas (for the plots) and one summary row.
# A run that fails is recorded with its error, and the others still run.
att_all <- list(); summ <- list(); raw_all <- list()
for (nm in names(runs)) {
  r  <- runs[[nm]]
  t0 <- Sys.time()
  res <- tryCatch({
    d <- get_panel(r)
    if (isTRUE(r$trim)) d <- trim_ps(d)
    k  <- setting(r, "anticipation", P$anticipation)   # years of anticipation in this run
    rw <- raw_trends(d, setting(r, "control_group", P$control_group)) |> mutate(run = nm, ant = k)
    cs <- cs_fit(thin(d), xf = setting(r, "xf", ~ 1),
                 anticipation  = setting(r, "anticipation", P$anticipation),
                 control_group = setting(r, "control_group", P$control_group),
                 est_method    = setting(r, "est_method", "dr"))
    es   <- aggte(cs, type = "dynamic", na.rm = TRUE)
    gp   <- aggte(cs, type = "group",   na.rm = TRUE)
    crit <- if (!is.null(cs$c) && is.finite(cs$c)) cs$c else 1.96
    att  <- tibble(run = nm, ant = k, cohort = cs$group, year = cs$t, att = cs$att, se = cs$se,
                   lo = att - crit * se, hi = att + crit * se)
    # Pre-period tests exclude the anticipation years (where effects are allowed)
    # and the base year. The pre-trend measure averages the four event times just
    # before the anticipation window: -5..-2 with no anticipation, shifted back by k.
    pre  <- filter(att, year < cohort - k, is.finite(se), se > 0)
    ok   <- es$egt %in% (-(k + 5)):(-(k + 2)) & is.finite(es$se.egt) & es$se.egt > 0
    list(att = att, raw = rw,
         row = tibble(run = nm,
                      treated_cells  = n_distinct(d$cell_id[d$cohort > 0]),
                      control_cells  = n_distinct(d$cell_id[d$cohort == 0]),
                      anticipation   = k,
                      mean_pre_beta  = mean(es$att.egt[ok]),     # size of the pre-trend (window above)
                      pre_betas_sig  = sum(pre$lo > 0 | pre$hi < 0),
                      pre_betas_all  = nrow(pre),
                      headline       = gp$overall.att,
                      headline_se    = gp$overall.se,
                      error          = NA_character_))
  }, error = function(e) list(att = NULL, row = tibble(run = nm, error = conditionMessage(e))))
  att_all[[nm]] <- res$att
  raw_all[[nm]] <- res$raw
  summ[[nm]]    <- res$row
  message(sprintf("%-16s %s (%.1f min)", nm, if (is.na(res$row$error)) "done" else
                    paste("FAILED:", res$row$error),
                  as.numeric(difftime(Sys.time(), t0, units = "mins"))))
}
att_all <- bind_rows(att_all) |>
  mutate(lab = paste("Cohort", cohort),
         period = factor(ifelse(year < cohort - ant, "Pre",
                         ifelse(year < cohort, "Anticipation", "Post")),
                         levels = c("Pre", "Anticipation", "Post")),
         run = factor(run, levels = names(runs)))
summ <- bind_rows(summ)
print(summ, width = Inf)
write.csv(summ,    file.path(DIAG, "diag_summary.csv"), row.names = FALSE)
write.csv(att_all, file.path(DIAG, "diag_attgt.csv"),   row.names = FALSE)

# ---- 4. One figure per run: all cohorts, one panel each ---------------------------
# Every run's figure uses the same y-range for a given cohort, so the
# individual PNGs can be compared side by side by eye.
lims  <- att_all |> group_by(lab) |>
  summarise(ymin = min(lo, na.rm = TRUE), ymax = max(hi, na.rm = TRUE), .groups = "drop") |>
  pivot_longer(c(ymin, ymax), values_to = "y")
vline <- distinct(att_all, lab, cohort)

plot_run <- function(d, title) {
  ggplot(d, aes(year, att, colour = period)) +
    geom_blank(data = lims, aes(x = 2001, y = y), inherit.aes = FALSE) +
    geom_hline(yintercept = 0) +
    geom_vline(data = vline, aes(xintercept = cohort - 0.5),
               linetype = "dashed", colour = "grey40") +
    geom_errorbar(aes(ymin = lo, ymax = hi), width = 0.3, na.rm = TRUE) +
    geom_point(size = 1.2) +
    facet_wrap(~ lab, ncol = 3, scales = "free_y") +
    scale_colour_manual(values = c(Pre = "grey35", Anticipation = "darkorange", Post = "red3"),
                        drop = FALSE) +
    labs(title = title, x = NULL, y = "ATT(g, t), cut share", colour = NULL) +
    theme_bw() + theme(legend.position = "bottom")
}
for (nm in levels(att_all$run)) {
  d <- filter(att_all, run == nm)
  if (nrow(d)) ggsave(file.path(DIAG, paste0("es_diag_", nm, ".png")),
                      plot_run(d, paste("Diagnostics, run", nm)), width = 11, height = 9)
}

# ---- 4b. Raw trends for each run (companion to its event-study figure) ----------
# Same layout as the raw-trends figure in 04: each cohort's mean cut share by
# calendar year against the run's comparison group, dashed line where
# treatment starts. Before the line the two series should move together.
for (nm in names(raw_all)) {
  rd <- raw_all[[nm]]
  if (is.null(rd) || !nrow(rd)) next
  ant_bar <- distinct(rd, lab, cohort, ant) |> filter(ant > 0)   # empty without anticipation
  p_rw <- ggplot(rd, aes(year, cut, colour = group)) +
    geom_rect(data = ant_bar, aes(xmin = cohort - ant, xmax = cohort, ymin = -Inf, ymax = Inf),
              inherit.aes = FALSE, fill = "grey60", alpha = 0.3) +
    geom_line() + geom_point(size = 0.8) +
    geom_vline(aes(xintercept = cohort - 0.5), linetype = "dashed", colour = "grey40") +
    facet_wrap(~ lab, ncol = 3) +
    scale_colour_manual(values = c("Treated cohort" = "red3", "Never treated" = "forestgreen",
                                   "Not yet treated" = "forestgreen")) +
    labs(title = paste("Raw trends, run", nm),
         subtitle = paste("Mean share of cell harvested, by cohort vs comparison group",
                          if (nrow(ant_bar)) "| grey bar = anticipation window" else ""),
         x = NULL, y = "Mean cut share", colour = NULL) +
    theme_bw() + theme(legend.position = "bottom")
  ggsave(file.path(DIAG, paste0("raw_trends_", nm, ".png")), p_rw, width = 11, height = 9)
}

# ---- 5. All runs overlaid: one panel per cohort, one colour per run ---------------
# Read it cohort by cohort: does a run flatten that cohort's pre-period betas
# compared with the baseline (black)?
cols_run <- setNames(c("black", scales::hue_pal()(length(runs) - 1)), names(runs))
p_all <- ggplot(att_all, aes(year, att, colour = run, group = run)) +
  geom_hline(yintercept = 0) +
  geom_vline(data = vline, aes(xintercept = cohort - 0.5),
             linetype = "dashed", colour = "grey40") +
  geom_errorbar(aes(ymin = lo, ymax = hi), width = 0, alpha = 0.35,
                position = position_dodge(width = 0.8), na.rm = TRUE) +
  geom_point(aes(shape = period), size = 1.3, position = position_dodge(width = 0.8)) +
  scale_shape_manual(values = c(Pre = 1, Anticipation = 17, Post = 16), drop = FALSE) +
  facet_wrap(~ lab, ncol = 2, scales = "free_y") +
  scale_colour_manual(values = cols_run) +
  labs(title = "Pre-trend diagnostics: cohort event studies under each run",
       subtitle = "First run listed (black) is the reference | open = pre, triangle = anticipation, filled = post",
       x = NULL, y = "ATT(g, t), cut share", colour = NULL, shape = NULL) +
  theme_bw() + theme(legend.position = "bottom") +
  guides(colour = guide_legend(nrow = 2))
ggsave(file.path(DIAG, "es_diag_all.png"), p_all, width = 14, height = 14)

message("Diagnostics saved in ", DIAG)
