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

# Applies the sample rules in order on the wide table (one row per cell,
# so this is fast), records how many cells each rule leaves, and only then
# reshapes the kept cells to a long cell-year panel.
build_panel <- function(wide, tau = P$tau, burn_max = P$burn_max,
                        never_frac = P$never_frac, cut_min = P$cut_min,
                        min_cohort = P$min_cohort, zone_min_share = P$zone_min_share) {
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

  # Each rule is cumulative; NA counts as failing the rule.
  steps <- list(
    "all cells in BC"          = rep(TRUE, nrow(cells)),
    "outcome observed all yrs" = cells$complete,
    "not infested 2001-05"     = cells$base_mpb < tau,
    "some 2001-05 cutting"     = cells$base_cut > cut_min,
    "low 2001-05 burn"         = cells$base_burn < burn_max,
    "pine share known"         = !is.na(cells$pine01),
    "clean never-treated band" = cells$cohort > 0 | cells$peak_mpb < tau * never_frac)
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
    mutate(treated   = as.integer(cohort > 0 & year >= cohort),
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

# Callaway-Sant'Anna with never-treated controls and a universal base period
# (every year compared with g-1, which gives the usual event-study picture).
cs_fit <- function(dat, xf = ~ 1, y = "cut_share") {
  did::att_gt(yname = y, tname = "year", idname = "cell_id", gname = "cohort",
              xformla = xf, data = as.data.frame(dat),
              control_group = "nevertreated", est_method = "dr",
              base_period = "universal",
              clustervars = c("cell_id", "block"))   # must include idname
}

# One overall Sun-Abraham effect and its standard error
sa_att <- function(m) {
  ct <- fixest::coeftable(summary(m, agg = "ATT"))
  c(est = ct["ATT", "Estimate"], se = ct["ATT", "Std. Error"])
}
