# =====================================================================
# 05_robustness.R: sensitivity of the headline (tau, neighbourhood radius,
# anticipation), Bacon decomposition, standard-error comparison (clustering vs
# Conley), spillover term, far controls, HonestDiD bounds. Every result is written to output/.../tables.
# Needs 03_clean.R and 04_estimate.R run first (panel and saved models).
# =====================================================================
source("R/00_setup.R")
library(fixest); library(did); library(bacondecomp); library(HonestDiD)
wide  <- read_parquet(file.path(DIR$clean, "cells_wide.parquet"))
panel <- read_parquet(file.path(DIR$clean, "panel_main.parquet"))
m     <- readRDS(file.path(DIR$clean, "models_main.rds"))

# Each section runs inside section(): an error prints a message and the script
# moves on, so one failure in an unattended run does not lose what follows.
# To rerun only some sections, set e.g. RUN_ONLY <- c("3", "5") before
# source("R/05_robustness.R"); sections are matched on their leading number.
if (!exists("RUN_ONLY")) RUN_ONLY <- NULL
section <- function(name, expr) {
  if (!is.null(RUN_ONLY) && !any(startsWith(name, RUN_ONLY))) return(invisible(NULL))
  message(format(Sys.time(), "%H:%M"), "  ", name)
  tryCatch(expr, error = function(e) message("  SECTION FAILED: ", conditionMessage(e)))
  invisible(NULL)
}

# Headline estimator (pine-adjusted CS, group aggregation) on one sample; a
# failed run returns NA instead of stopping the loop it sits in.
run_cs <- function(d, anticipation = P$anticipation) {
  r <- tryCatch({
    a <- agg_cs(cs_fit(thin(d), ~ pine01, anticipation = anticipation),
               type = "group", na.rm = TRUE)
    c(a$overall.att, a$overall.se)
  }, error = function(e) { message("  run failed: ", conditionMessage(e)); c(NA_real_, NA_real_) })
  tibble(treated  = n_distinct(d$cell_id[d$cohort > 0]),
         controls = n_distinct(d$cell_id[d$cohort == 0]),
         est = r[1], se = r[2])
}


# ---- 1. Sensitivity: change one choice, keep the rest at the main spec -------
# The row at the main value (tau 0.10, 2 km, 1 year) reproduces the headline
# "CS group + pine" and doubles as a check.
section("1a. tau sensitivity", {
  nb_main <- nbhd_cut(wide, P$nbhd_km)
  sens_tau <- map_dfr(c(0.05, 0.10, 0.25), function(tau)
    bind_cols(tibble(tau = tau), run_cs(build_panel(wide, tau = tau, nbhd = nb_main)$panel)))
  print(sens_tau)
  write.csv(sens_tau, file.path(DIR$tab, "sens_tau.csv"), row.names = FALSE)
})

section("1b. neighbourhood radius sensitivity", {
  sens_radius <- map_dfr(c(2, 5, 10), function(km)
    bind_cols(tibble(nbhd_km = km), run_cs(build_panel(wide, nbhd = nbhd_cut(wide, km))$panel)))
  print(sens_radius)
  write.csv(sens_radius, file.path(DIR$tab, "sens_radius.csv"), row.names = FALSE)
})

# Same sample; only the number of years in which firms may react before the
# recorded treatment year changes (CS base period moves back with it).
section("1c. anticipation sensitivity", {
  sens_ant <- map_dfr(1:3, function(k)
    bind_cols(tibble(anticipation = k), run_cs(panel, anticipation = k)))
  print(sens_ant)
  write.csv(sens_ant, file.path(DIR$tab, "sens_anticipation.csv"), row.names = FALSE)
})


# ---- 2. Why TWFE can mislead: Goodman-Bacon on a random 3,000 cells ----------
# Splits the TWFE coefficient into 2x2 comparisons; "Later vs Earlier Treated"
# uses already-treated cells as controls (the problematic weight).
set.seed(1)
ids  <- sample(unique(panel$cell_id), min(3000, n_distinct(panel$cell_id)))
samp <- filter(panel, cell_id %in% ids)
section("2. Bacon decomposition", {
  bd <- bacon(cut_share ~ treated, data = as.data.frame(samp),
              id_var = "cell_id", time_var = "year")
  bw <- bd |> group_by(type) |>
    # avg_est first: once summarise() creates the summed weight column, later
    # expressions would see that single number instead of the per-row weights
    summarise(avg_est = weighted.mean(estimate, weight), weight = sum(weight), .groups = "drop")
  print(bw)
  write.csv(bw, file.path(DIR$tab, "bacon_weights.csv"), row.names = FALSE)
})


# ---- 3. Standard errors under different spatial assumptions; spillover term ----
# Main inference clusters on 50 km blocks (246 blocks). This section shows how
# much that choice matters. (a) TWFE on the 3,000-cell sample with errors that
# allow no spatial correlation (heteroskedasticity-robust), 50 km and 100 km
# blocks, and Conley errors that let correlation decline with distance up to
# 30 / 50 / 100 km. (b) The headline estimator (pine-adjusted CS) refit with
# 50 km and with 100 km blocks: same data and seeds, so only the standard error
# can differ. did fixes the cluster variable at estimation, hence the refit.
# (c) Spillover term added to TWFE + pine (Table 2 column 2), so the comparison
# changes one thing: neighbours' infestation within P$nbr_m (18 km).
grid1k <- rast(file.path(DIR$interim, "mpb_2001.tif"))   # the 1 km grid cell_id refers to
block_of <- function(ids, km) {
  xy <- xyFromCell(grid1k, ids)
  as.integer(factor(paste(floor(xy[, 1] / (km * 1000)), floor(xy[, 2] / (km * 1000)))))
}
cell_b100 <- tibble(cell_id = unique(panel$cell_id)) |>
  mutate(block100 = block_of(cell_id, 100))

section("3a. Standard-error comparison (TWFE, 3,000 cells)", {
  s3   <- left_join(samp, cell_b100, by = "cell_id")
  tw_s <- feols(cut_share ~ treated | cell_id + year, data = s3)
  se_of <- function(v) se(summary(tw_s, vcov = v))[["treated"]]
  se_tab <- tibble(
    errors = c("No clustering (heteroskedasticity-robust)",
               "Clustered, 50 km blocks (main)", "Clustered, 100 km blocks",
               "Conley, 30 km", "Conley, 50 km", "Conley, 100 km"),
    clusters = c(NA, n_distinct(s3$block), n_distinct(s3$block100), NA, NA, NA),
    est = coef(tw_s)[["treated"]],
    se  = c(se_of("hetero"), se_of(~block), se_of(~block100),
            sapply(c(30, 50, 100), function(k)
              se_of(vcov_conley(tw_s, lat = "lat", lon = "lon", cutoff = k)))))
  se_tab$ratio_to_main <- se_tab$se / se_tab$se[2]
  print(se_tab)
  write.csv(se_tab, file.path(DIR$tab, "se_comparison_twfe.csv"), row.names = FALSE)
})

section("3b. Headline (pine-adjusted CS) with 50 km vs 100 km blocks", {
  pt <- thin(left_join(panel, cell_b100, by = "cell_id"))
  fit_blocks <- function(bcol) {
    d <- pt; d$block <- d[[bcol]]          # cs_fit() clusters on "block"; it also sets P$seed
    agg_cs(cs_fit(d, ~ pine01), type = "group", na.rm = TRUE)
  }
  a50  <- fit_blocks("block")
  a100 <- fit_blocks("block100")
  cs_se <- tibble(blocks_km = c(50, 100),
                  clusters  = c(n_distinct(pt$block), n_distinct(pt$block100)),
                  est = c(a50$overall.att, a100$overall.att),
                  se  = c(a50$overall.se,  a100$overall.se))
  print(cs_se)
  write.csv(cs_se, file.path(DIR$tab, "se_comparison_cs.csv"), row.names = FALSE)
})

section("3c. Spillover term (TWFE + pine)", {
  tw_sp <- feols(cut_share ~ treated + nbr_share + i(year, pine01, ref = 2005) |
                   cell_id + year, data = panel, cluster = ~block)
  sp_tab <- tibble(term = c("treated", "nbr_share"),
                   est  = coef(tw_sp)[c("treated", "nbr_share")],
                   se   = se(tw_sp)[c("treated", "nbr_share")])
  print(sp_tab)
  write.csv(sp_tab, file.path(DIR$tab, "spillover_pine.csv"), row.names = FALSE)
})


# ---- 4. Far controls: the headline estimator with nearby controls removed -------
# If the estimate barely moves as the buffer grows, spillovers into controls are
# not driving it. Treated cells are always kept; only controls are dropped.
# Fewer controls -> less thinning, so small buffers keep as many as the run allows.
section("4. Far controls", {
  dk  <- dist_to_infested(wide)
  far <- map_dfr(P$buffer_km, function(b) {
    d <- panel |> left_join(dk, by = "cell_id") |> filter(cohort > 0 | dist_km >= b)
    n_ctrl <- n_distinct(d$cell_id[d$cohort == 0])
    a <- tryCatch(agg_cs(cs_fit(thin(d, frac = min(1, 20000 / n_ctrl)), ~ pine01),
                        type = "group", na.rm = TRUE), error = function(e) NULL)
    tibble(buffer_km = b, controls = n_ctrl,
           est = if (is.null(a)) NA_real_ else a$overall.att,
           se  = if (is.null(a)) NA_real_ else a$overall.se)
  })
  print(far)
  write.csv(far, file.path(DIR$tab, "far_controls.csv"), row.names = FALSE)
})


# ---- 5. HonestDiD: how large a pre-trend violation could the result survive? ----
# Pine-adjusted CS event study (the headline model) on -5..+8 (the full window
# gave uninformative bounds). With anticipation k the reference period is
# -(1 + k), fixed at zero, so it is dropped. Pre-periods: before the reference.
# Post: the anticipation years and after. Target: the average effect over event
# times 0..8, which matches the ATT. Mbar = 1 allows post-period violations as
# large as the largest pre-period one. Grid in steps of 0.05 to locate the
# breakdown value: the smallest Mbar whose interval contains zero. Covariance
# from the influence functions (ignores block clustering; say so in the paper).
section("5. HonestDiD (pine-adjusted event study)", {
  ref  <- -(1 + P$anticipation)
  es   <- agg_cs(m$cs1, type = "dynamic", min_e = -5, max_e = 8, na.rm = TRUE)
  keep <- es$egt != ref
  e    <- es$egt[keep]
  infl <- es$inf.function$dynamic.inf.func.e[, keep, drop = FALSE]
  V    <- crossprod(infl) / nrow(infl)^2
  n_pre  <- sum(e < ref)
  n_post <- sum(e > ref)
  l_vec  <- as.numeric(e[e > ref] >= 0)
  l_vec  <- l_vec / sum(l_vec)
  orig <- constructOriginalCS(betahat = es$att.egt[keep], sigma = V,
                              numPrePeriods = n_pre, numPostPeriods = n_post, l_vec = l_vec)
  hd   <- createSensitivityResults_relativeMagnitudes(
            betahat = es$att.egt[keep], sigma = V,
            numPrePeriods = n_pre, numPostPeriods = n_post,
            Mbarvec = c(seq(0.05, 1, by = 0.05), 1.5, 2), l_vec = l_vec)
  hd_tab <- bind_rows(mutate(as_tibble(orig), Mbar = 0), as_tibble(hd)) |>
    mutate(contains_zero = lb <= 0 & ub >= 0)
  bd_val <- suppressWarnings(min(hd_tab$Mbar[hd_tab$contains_zero]))
  message("  Breakdown value (smallest Mbar whose interval contains 0): ", bd_val)
  print(hd_tab, n = Inf)
  write.csv(hd_tab, file.path(DIR$tab, "honestdid_pine.csv"), row.names = FALSE)
})

message(format(Sys.time(), "%H:%M"), "  05_robustness.R finished")
