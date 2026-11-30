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
es0 <- aggte(cs0, type = "dynamic", min_e = E_WIN[1], max_e = E_WIN[2], na.rm = TRUE)
es1 <- aggte(cs1, type = "dynamic", min_e = E_WIN[1], max_e = E_WIN[2], na.rm = TRUE)
ggsave(file.path(DIR$fig, "es_cs_uncond.png"), ggdid(es0), width = 7, height = 4)
ggsave(file.path(DIR$fig, "es_cs_pine.png"),   ggdid(es1), width = 7, height = 4)
att0    <- aggte(cs0, type = "group",  na.rm = TRUE)
att1    <- aggte(cs1, type = "group",  na.rm = TRUE)
simple0 <- aggte(cs0, type = "simple", na.rm = TRUE)

# ---- 3. Sun-Abraham: the same idea as one regression, a second check --------
sa0 <- feols(cut_share ~ sunab(cohort_sa, year) | cell_id + year,
             data = panel, cluster = ~block)
sa1 <- feols(cut_share ~ sunab(cohort_sa, year) + i(year, pine01, ref = 2005) |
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

# Cohort-level figures and titled event-study plots
source("R/04b_plots.R")
