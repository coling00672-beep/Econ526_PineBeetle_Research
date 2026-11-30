# =====================================================================
# 05_robustness.R: thresholds, Bacon decomposition, Conley errors,
# spillover term, HonestDiD bounds, and the fire aside.
# =====================================================================
source("R/00_setup.R")
library(fixest); library(did); library(bacondecomp); library(HonestDiD)
wide  <- read_parquet(file.path(DIR$clean, "cells_wide.parquet"))
panel <- read_parquet(file.path(DIR$clean, "panel_main.parquet"))
m     <- readRDS(file.path(DIR$clean, "models_main.rds"))

# ---- 1. Threshold sensitivity: rebuild the sample at each tau ---------------
sens <- map_dfr(c(0.05, 0.10, 0.25), function(tau) {
  d <- build_panel(wide, tau = tau)$panel
  a <- aggte(cs_fit(thin(d), ~ pine01), type = "group", na.rm = TRUE)
  tibble(tau = tau, cells = n_distinct(d$cell_id), est = a$overall.att, se = a$overall.se)
})
print(sens)
write.csv(sens, file.path(DIR$tab, "sens_tau.csv"), row.names = FALSE)

# ---- 2. Why TWFE is biased here: Goodman-Bacon on a random 3,000 cells -------
set.seed(1)
ids  <- sample(unique(panel$cell_id), min(3000, n_distinct(panel$cell_id)))
samp <- filter(panel, cell_id %in% ids)
bd   <- bacon(cut_share ~ treated, data = as.data.frame(samp),
              id_var = "cell_id", time_var = "year")
print(bd |> group_by(type) |> summarise(weight = sum(weight)))   # weight on bad comparisons

# ---- 3. Conley spatial errors on the same sample (cutoff in km) ---------------
tw_s <- feols(cut_share ~ treated | cell_id + year, data = samp)
print(summary(tw_s, vcov = vcov_conley(tw_s, lat = "lat", lon = "lon", cutoff = 30)))

# ---- 4. Spillover: neighbours' infestation share ---------------------------------
# Neighbours' infestation within P$nbr_m (18 km). A nonzero coefficient means
# infestation nearby changes a cell's own logging (salvage displacement,
# pre-emptive cutting), so never-treated cells are not clean controls.
twfe_sp <- feols(cut_share ~ treated + nbr_share | cell_id + year,
                 data = panel, cluster = ~block)
print(summary(twfe_sp))

# ---- 4b. Far controls: the headline estimator with nearby controls removed -------
# If the estimate barely moves as the buffer grows, spillovers into controls are
# not driving it. Treated cells are always kept; only controls are dropped.
# Fewer controls -> less thinning, so small buffers keep as many as the run allows.
dk  <- dist_to_infested(wide)
far <- map_dfr(P$buffer_km, function(b) {
  d <- panel |> left_join(dk, by = "cell_id") |> filter(cohort > 0 | dist_km >= b)
  n_ctrl <- n_distinct(d$cell_id[d$cohort == 0])
  a <- tryCatch(aggte(cs_fit(thin(d, frac = min(1, 20000 / n_ctrl)), ~ pine01),
                      type = "group", na.rm = TRUE), error = function(e) NULL)
  tibble(buffer_km = b, controls = n_ctrl,
         est = if (is.null(a)) NA_real_ else a$overall.att,
         se  = if (is.null(a)) NA_real_ else a$overall.se)
})
print(far)
write.csv(far, file.path(DIR$tab, "far_controls.csv"), row.names = FALSE)

# ---- 5. HonestDiD: how large a pretrend violation could the result survive? ----
# Covariance from the influence functions (ignores block clustering; say so).
es0  <- m$es0
infl <- es0$inf.function$dynamic.inf.func.e
n    <- nrow(infl)
ref  <- which(es0$egt == -1)
V    <- (crossprod(infl) / n^2)[-ref, -ref]
hd <- createSensitivityResults_relativeMagnitudes(
  betahat = es0$att.egt[-ref], sigma = V,
  numPrePeriods = sum(es0$egt < -1), numPostPeriods = sum(es0$egt >= 0),
  Mbarvec = seq(0.5, 2, by = 0.5))
print(hd)

# ---- 6. Fire aside: does infestation raise burning? ------------------------------
# Keeps heavily burned cells (burn_max = Inf) because fire is now the outcome.
fire_panel <- build_panel(wide, burn_max = Inf)$panel |> thin()
fire <- aggte(cs_fit(fire_panel, y = "burn_share"), type = "group", na.rm = TRUE)
summary(fire)
