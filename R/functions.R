# =====================================================================
# functions.R: helpers shared by 03-05. Sourced by 00_setup.R.
# =====================================================================

# rasterbc's own download links (frdr-dfdr.ca/repo/files/...) no longer connect
# (tested 2026-11-28), but FRDR's Globus server still serves the same files.
# fetch_tile() downloads a sheet from there into the folder rasterbc would use,
# then reads it. It tries Globus's new domain first, then the old one.
HOSTS      <- c("https://g-772fa5.cd4fe.0ec8.gaccess.io",
                "https://g-772fa5.cd4fe.0ec8.data.globus.org")
REMOTE_DIR <- "/1/published/publication_278/submitted_data/"
options(timeout = max(600, getOption("timeout")))   # large sheets on slow connections

fetch_tile <- function(sheet, collection, varname, yr = NULL) {
  rel <- if (is.null(yr)) sprintf("%s/blocks/%s_%s.tif", collection, varname, sheet)   # no year (zones)
         else sprintf("%s/blocks/%d/%s_%d_%s.tif", collection, yr, varname, yr, sheet)
  local <- file.path(DIR$raw, rel)
  if (!file.exists(local)) {
    dir.create(dirname(local), recursive = TRUE, showWarnings = FALSE)
    tmp <- paste0(local, ".part")   # a half-finished download never looks complete
    ok  <- FALSE
    for (h in HOSTS) {
      ok <- tryCatch(download.file(paste0(h, REMOTE_DIR, rel), tmp, mode = "wb", quiet = TRUE) == 0,
                     error = function(e) FALSE, warning = function(w) FALSE)
      ok <- ok && file.exists(tmp) && file.size(tmp) > 1000
      if (ok) break
    }
    if (!ok) {
      unlink(tmp)
      stop("could not download ", rel, " from ", paste(HOSTS, collapse = " or "))
    }
    file.rename(tmp, local)
  }
  rast(local)
}

# One sheet, one year of a layer, scaled to 0-1; several varnames are
# multiplied (the pine share). Downloads on first use, reads the copy after.
load_layer <- function(sheet, v, yr) {
  if (isTRUE(v$timeless)) yr <- NULL
  rs <- lapply(v$varname, function(vn) fetch_tile(sheet, v$collection, vn, yr) / v$scale)
  Reduce(`*`, rs)
}

# Columns key_YEAR of the wide table as a matrix; row-wise max ignoring NA.
cols   <- function(d, key, yrs) as.matrix(d[paste0(key, "_", yrs)])
rowMax <- function(m) do.call(pmax, c(as.data.frame(m), na.rm = TRUE))

# Summed 2001-05 cut share within nbhd_km of each cell (own cell included),
# from the 1 km cut layers saved by 02_import.R. Used by the neighbourhood rule.
# Returns one value per row of the wide table.
nbhd_cut <- function(wide, km = P$nbhd_km) {
  cut <- rast(file.path(DIR$interim, sprintf("cut_%d.tif", PRE)))
  tot <- sum(cut, na.rm = TRUE)
  w   <- (focalMat(tot, km * 1000, type = "circle") > 0) * 1
  nb  <- focal(ifel(is.na(tot), 0, tot), w, fun = "sum", na.rm = TRUE)
  values(nb, mat = FALSE)[wide$cell_id]
}

# Applies the sample rules in order on the wide table (one row per cell,
# so this is fast), records how many cells each rule leaves, and only then
# reshapes the kept cells to a long cell-year panel.
build_panel <- function(wide, tau = P$tau, burn_max = P$burn_max,
                        never_frac = P$never_frac, cut_min = P$cut_min,
                        min_cohort = P$min_cohort, zone_min_share = P$zone_min_share,
                        pre_rule = P$pre_rule, sample_rule = P$sample_rule, nbhd = NULL) {
  stopifnot(pre_rule %in% c("asymmetric", "symmetric"),
            sample_rule %in% c("cell", "neighbourhood"))
  # Cohort = first year from 2006 on in which IBM_mid share reaches tau (0 = never)
  post <- cols(wide, "mpb", POST) >= tau
  post[is.na(post)] <- FALSE
  cells <- tibble(
    cell_id   = wide$cell_id, x = wide$x, y = wide$y, pine01 = wide$pine01, zone = wide$zone,
    base_cut  = rowSums(cols(wide, "cut",  PRE), na.rm = TRUE),
    base_burn = rowSums(cols(wide, "burn", PRE), na.rm = TRUE),
    base_mpb  = rowMax(cols(wide, "mpb", PRE)),
    peak_mpb  = rowMax(cols(wide, "mpb", YEARS)),
    complete  = rowSums(is.na(cols(wide, "cut", YEARS))) == 0,
    cohort    = ifelse(rowSums(post) > 0,
                       POST[max.col(post * 1, ties.method = "first")], 0L))

  # The two switchable rules (see pre_rule and sample_rule in 00_setup.R).
  # nbhd can be passed in precomputed, so repeated calls skip the raster step.
  pre_cap <- if (pre_rule == "symmetric") tau * never_frac else tau
  cut_ok  <- if (sample_rule == "neighbourhood") {
    if (is.null(nbhd)) nbhd <- nbhd_cut(wide)
    nbhd > cut_min
  } else cells$base_cut > cut_min

  # Each rule is cumulative; NA counts as failing the rule.
  steps <- list(
    "all cells in BC"          = rep(TRUE, nrow(cells)),
    "outcome observed all yrs" = cells$complete,
    "not infested 2001-05"     = cells$base_mpb < pre_cap,
    "some 2001-05 cutting"     = cut_ok,
    "low 2001-05 burn"         = cells$base_burn < burn_max,
    "pine share known"         = !is.na(cells$pine01),
    "clean never-treated band" = cells$cohort > 0 | cells$peak_mpb < tau * never_frac)
  if (pre_rule == "symmetric")
    names(steps)[3] <- sprintf("not infested 2001-05 (below %.3f)", pre_cap)
  if (sample_rule == "neighbourhood")
    names(steps)[4] <- sprintf("2001-05 cutting within %g km", P$nbhd_km)
  flags <- Reduce(`&`, map(steps, ~ .x %in% TRUE), accumulate = TRUE)

  # Two rules that depend on who survived the rules above, so they come last.
  # Small cohorts: their cells are dropped, not turned into controls.
  prev  <- flags[[length(flags)]]
  csize <- table(cells$cohort[prev & cells$cohort > 0])
  small <- as.integer(names(csize)[csize < min_cohort])
  f_coh <- prev & !(cells$cohort %in% small)
  # Zones: keep zones holding at least zone_min_share of the treated cells.
  tz    <- table(cells$zone[f_coh & cells$cohort > 0])
  keepz <- as.integer(names(tz)[tz / sum(tz) >= zone_min_share])
  f_zon <- if (is.na(zone_min_share)) f_coh else f_coh & cells$zone %in% keepz
  flags <- c(flags, list(f_coh, f_zon))
  attrition <- tibble(step = c(names(steps), "cohorts >= min size", "zones with treated cells"),
                      cells_left = map_int(flags, sum))
  keep      <- cells[flags[[length(flags)]], ]

  # Coordinates for Conley errors, and 50 km blocks for clustering
  ll <- st_as_sf(keep, coords = c("x", "y"), crs = 3005) |>
    st_transform(4326) |> st_coordinates()
  keep <- mutate(keep, lon = ll[, 1], lat = ll[, 2],
                 block = as.integer(factor(paste(floor(x / P$block_m), floor(y / P$block_m)))))

  panel <- wide |>
    semi_join(keep, by = "cell_id") |>
    select(cell_id, matches("^(cut|mpb|burn|nbr)_\\d{4}$")) |>
    pivot_longer(-cell_id, names_to = c(".value", "year"), names_sep = "_") |>
    rename(cut_share = cut, mpb_share = mpb, burn_share = burn, nbr_share = nbr) |>
    mutate(year = as.integer(year)) |>
    left_join(select(keep, cell_id, cohort, pine01, block, lon, lat), by = "cell_id") |>
    # TWFE dummy switches on P$anticipation years before the cohort year, matching
    # cs_fit() and Sun-Abraham (firms react before the survey records the attack).
    mutate(treated   = as.integer(cohort > 0 & year >= cohort - P$anticipation),
           cohort_sa = ifelse(cohort == 0, 10000L, cohort))   # fixest code for never-treated
  list(panel = panel, attrition = attrition, cells = keep)
}

# Distance (km) from every cell to the nearest cell whose IBM share ever reaches
# tau. Cells later dropped from the sample still count as sources: their beetles
# and salvage still affect neighbours. Uses the 1 km grid saved by 02_import.R.
dist_to_infested <- function(wide, tau = P$tau) {
  g   <- rast(file.path(DIR$interim, "mpb_2001.tif"))
  src <- init(rast(g), NA)
  hit <- (rowMax(cols(wide, "mpb", YEARS)) >= tau) %in% TRUE
  src[wide$cell_id[hit]] <- 1
  d <- distance(src)   # metres to the nearest source cell; 0 for sources
  tibble(cell_id = wide$cell_id, dist_km = values(d, mat = FALSE)[wide$cell_id] / 1000)
}

# att_gt slows down with millions of rows. Keep every treated cell and a random
# share of never-treated cells; estimates stay valid, only less precise.
thin <- function(dat, frac = 0.2, seed = 1) {
  set.seed(seed)
  never <- dat |> filter(cohort == 0) |> distinct(cell_id) |> slice_sample(prop = frac)
  dat |> filter(cohort > 0 | cell_id %in% never$cell_id)
}

# Callaway-Sant'Anna with a universal base period (every year compared with
# g-1, or g-1-anticipation, which gives the usual event-study picture).
# Control group and anticipation follow the switches in 00_setup.R unless
# given; est_method can be "dr" (doubly robust), "reg" or "ipw".
cs_fit <- function(dat, xf = ~ 1, y = "cut_share", anticipation = P$anticipation,
                   control_group = P$control_group, est_method = "dr") {
  # Evaluate the data first: R evaluates arguments lazily, and a call such as
  # cs_fit(thin(d)) would otherwise run thin() (which sets its own seed) after
  # the line below and override it.
  force(dat)
  set.seed(P$seed)   # fixes the bootstrap draws inside att_gt
  did::att_gt(yname = y, tname = "year", idname = "cell_id", gname = "cohort",
              xformla = xf, data = as.data.frame(dat),
              control_group = control_group, anticipation = anticipation,
              est_method = est_method,
              base_period = "universal",
              clustervars = c("cell_id", "block"))   # must include idname
}

# aggte() with its own fixed bootstrap seed. aggte draws new random numbers for
# its standard errors and bands, so without this the same estimate gets a
# slightly different standard error depending on what ran before it. The model
# is evaluated first (lazy arguments), then the seed is set.
agg_cs <- function(cs, ...) {
  force(cs)
  set.seed(P$seed)
  did::aggte(cs, ...)
}

# One overall Sun-Abraham effect and its standard error
sa_att <- function(m) {
  ct <- fixest::coeftable(summary(m, agg = "ATT"))
  c(est = ct["ATT", "Estimate"], se = ct["ATT", "Std. Error"])
}
