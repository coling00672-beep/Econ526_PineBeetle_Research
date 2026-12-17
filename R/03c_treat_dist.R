# =====================================================================
# 03c_treat_dist.R: year-by-year distribution of infestation (IBM_mid share)
# among treated cells. Reads the panel saved by 03_clean.R; estimates nothing.
# Writes one histogram per year, one combined grid, and a summary table.
# =====================================================================
source("R/00_setup.R")
library(ggplot2)
panel <- read_parquet(file.path(DIR$clean, "panel_main.parquet"))

PLOT_YEARS <- YEARS   # 2001-2018; narrow here (e.g. 2002:2018) if you want fewer plots
out_dir <- file.path(DIR$fig, "treat_dist")
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

# Treated cells only. Each cell-year is labelled by whether its cohort year
# (first year >= tau) has arrived, so pre-crossing infestation shows up
# separately: infestation below tau before the cohort year is "dose" the
# binary design ignores.
tr <- panel |>
  filter(cohort > 0, year %in% PLOT_YEARS, !is.na(mpb_share)) |>
  mutate(status = factor(ifelse(year >= cohort, "At/after cohort year", "Before cohort year"),
                         levels = c("Before cohort year", "At/after cohort year")))

# ---- 1. Summary table: one row per year ---------------------------------------
# Most treated cell-years are exactly 0, which would swamp a histogram, so the
# zero share is reported here and in each plot's subtitle, and the histograms
# show positive values only.
summ <- tr |>
  group_by(year) |>
  summarise(cells        = n(),
            share_zero   = mean(mpb_share == 0),
            share_ge_tau = mean(mpb_share >= P$tau),
            mean         = mean(mpb_share),
            p50_pos      = median(mpb_share[mpb_share > 0]),
            p90_pos      = quantile(mpb_share[mpb_share > 0], 0.9, names = FALSE),
            max          = max(mpb_share),
            .groups = "drop")
print(summ, n = Inf)
write.csv(summ, file.path(DIR$tab, "mpb_dist_by_year.csv"), row.names = FALSE)

# ---- 2. Shared plot settings ----------------------------------------------------
# One x-axis for every year (0 to the largest share seen), so the plots can be
# compared side by side. Dashed line = tau, dotted line = never-treated ceiling.
pos   <- filter(tr, mpb_share > 0)
x_max <- max(pos$mpb_share, P$tau)
bw    <- x_max / 50
cols  <- c("Before cohort year" = "grey60", "At/after cohort year" = "firebrick")
base_layers <- list(
  geom_histogram(binwidth = bw, boundary = 0, position = "stack"),
  geom_vline(xintercept = P$tau, linetype = "dashed"),
  geom_vline(xintercept = P$tau * P$never_frac, linetype = "dotted"),
  scale_fill_manual(values = cols, drop = FALSE),
  coord_cartesian(xlim = c(0, x_max)),
  labs(x = "IBM_mid share of cell (positive values only)", y = "Treated cells", fill = NULL),
  theme_minimal(base_size = 11),
  theme(legend.position = "bottom"))

# ---- 3. One plot per year --------------------------------------------------------
for (yr in PLOT_YEARS) {
  s  <- filter(summ, year == yr)
  d  <- filter(pos, year == yr)
  p  <- ggplot(d, aes(mpb_share, fill = status)) + base_layers +
    labs(title = sprintf("Infestation among treated cells, %d", yr),
         subtitle = sprintf("%d cells: %.0f%% at zero (not shown), %.0f%% at or above tau = %.2f",
                            s$cells, 100 * s$share_zero, 100 * s$share_ge_tau, P$tau))
  if (nrow(d) == 0) p <- p + annotate("text", x = x_max / 2, y = 0, label = "no positive values")
  ggsave(file.path(out_dir, sprintf("mpb_dist_%d.png", yr)), p, width = 7, height = 4.5, dpi = 200)
}

# ---- 4. All years on one page -----------------------------------------------------
# Free y-axes: counts differ a lot between years, and the shape is the point.
lab <- setNames(sprintf("%d (%.0f%% zero)", summ$year, 100 * summ$share_zero), summ$year)
p_all <- ggplot(pos, aes(mpb_share, fill = status)) + base_layers +
  facet_wrap(~ year, ncol = 3, scales = "free_y", labeller = as_labeller(lab)) +
  labs(title = "Infestation among treated cells, by year",
       subtitle = "Dashed line = tau; dotted line = never-treated ceiling")
ggsave(file.path(out_dir, "mpb_dist_all_years.png"), p_all,
       width = 10, height = 2.2 * ceiling(length(PLOT_YEARS) / 3) + 1, dpi = 200)

cat("Plots written to", out_dir, "\n")
