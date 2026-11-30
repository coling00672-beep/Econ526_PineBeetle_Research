# =====================================================================
# Mountain pine beetle and logging in BC: pipeline skeleton
# Needs R >= 4.1 (native pipe |>). Written without being run, so expect
# small fixes on first run; check each section's output before moving on.
# =====================================================================

# ---- 0. Setup --------------------------------------------------------
library(rasterbc)   # downloads and opens the 100 m rasters
library(terra)      # raster processing; works from disk in chunks
library(sf)         # tile polygons and coordinate conversion
library(arrow)      # parquet files you can query without loading them
library(dplyr)
library(tidyr)
library(purrr)
library(fixest)     # TWFE, Sun-Abraham, Conley standard errors
library(did)        # Callaway-Sant'Anna

# Where rasterbc keeps the raw map-sheet files. Pulling every layer needs
# about 30 GB, so choose a drive with space.
datadir_bc("D:/rasterbc_data", quiet = TRUE)
TILE_DIR <- "tiles"   # one parquet file per tile is written here
dir.create(TILE_DIR, showWarnings = FALSE)

# Every choice from the roadmap's "Decisions" section lives here, so
# changing a threshold never means editing code further down.
P <- list(
  tau        = 0.10,    # infestation share that makes a cell treated
  never_frac = 0.5,     # never-treated: peak share stays below tau * never_frac
  burn_max   = 0.05,    # drop cells whose 2001-2005 summed burn share reaches this
  cell_m     = 1000,    # analysis cell size, metres
  tile_m     = 100000,  # processing tile size, metres
  nbr_m      = 10000,   # radius of the spillover exposure term, metres
  block_m    = 50000    # side of the blocks used for clustering, metres
)
YEARS <- 2001:2018


# ---- 1. Pilot: inspect the raw layers before building anything -------
# Browse each collection. In the fids listing, look for the mountain pine
# beetle variables (FIDS code IBM; confirm in the output).
listdata_bc(collection = "fids", verbose = 2)
listdata_bc(collection = "cutblocks", verbose = 2)
listdata_bc(collection = "nfdb", verbose = 2)
listdata_bc(collection = "pine", verbose = 2)

# Fill in the variable names from those listings. The check stops the
# script if any are still missing.
VARS <- list(
  cut  = list(collection = "cutblocks", varname = NA_character_),
  mpb  = list(collection = "fids",      varname = NA_character_),  # severity classes may need combining
  burn = list(collection = "nfdb",      varname = NA_character_),
  pine = list(collection = "pine",      varname = NA_character_)   # 2001 layer only
)
stopifnot(!anyNA(map_chr(VARS, "varname")))

# Open one map sheet for 2008 ("093G" is a central-interior sheet; any code
# in rasterbc::ntspoly_bc$NTS_SNRC works).
pilot <- "093G"
stopifnot(pilot %in% rasterbc::ntspoly_bc$NTS_SNRC)
pr <- imap(VARS[c("cut", "mpb", "burn")], function(v, nm) {
  opendata_bc(geo = pilot, collection = v$collection,
              varname = v$varname, year = 2008)
})

# What to learn here: cell size, projection, which values occur (0/1,
# classes, NA outside BC?), and whether the grid edges sit on multiples of 100 m.
res(pr$cut); origin(pr$cut); crs(pr$cut, describe = TRUE)$code
map(pr, freq)
plot(pr$mpb)

# Turn each raw layer into "this 100 m cell was cut / infested / burned that
# year" (0/1). EDIT after reading the freq() output above.
RECODE <- list(
  cut  = function(r) r > 0,
  mpb  = function(r) r > 0,    # or combine severity classes here
  burn = function(r) r > 0,
  pine = function(r) r         # rescale to 0-1 here if the layer is a percentage
)


# ---- 2. Tiled import: aggregate to 1 km, write one parquet per tile ---
# Global 1 km grid. Every tile is cut from it, so cell_id means the same
# thing in every file.
bc     <- st_transform(rasterbc::ntspoly_bc, 3005)   # mapsheet polygons, BC Albers
bc_all <- st_union(bc)
bb     <- st_bbox(bc)
gx0 <- floor(bb[["xmin"]] / P$tile_m) * P$tile_m
gx1 <- ceiling(bb[["xmax"]] / P$tile_m) * P$tile_m
gy0 <- floor(bb[["ymin"]] / P$tile_m) * P$tile_m
gy1 <- ceiling(bb[["ymax"]] / P$tile_m) * P$tile_m
tmpl <- rast(xmin = gx0, xmax = gx1, ymin = gy0, ymax = gy1,
             resolution = P$cell_m, crs = "EPSG:3005")

# Square tiles over BC; keep only those touching the province.
tile_poly <- function(tx, ty, pad = 0) {
  st_as_sfc(st_bbox(c(xmin = tx - pad, ymin = ty - pad,
                      xmax = tx + P$tile_m + pad, ymax = ty + P$tile_m + pad),
                    crs = st_crs(3005)))
}
tiles <- expand_grid(tx = seq(gx0, gx1 - P$tile_m, by = P$tile_m),
                     ty = seq(gy0, gy1 - P$tile_m, by = P$tile_m)) |>
  filter(map2_lgl(tx, ty, function(a, b) {
    lengths(st_intersects(tile_poly(a, b), bc_all)) > 0
  })) |>
  mutate(id = row_number())

# One variable-year over one tile, as a share per 1 km cell. resample(...,
# "average") takes the mean of the 100 m cells under each 1 km cell, so a
# 0/1 layer becomes the share of the cell affected.
read_share <- function(v, yr, geo, grid, recode) {
  r <- opendata_bc(geo = geo, collection = v$collection, varname = v$varname,
                   year = yr, type = "clip", quiet = TRUE)
  resample(recode(r) * 1, grid, method = "average")   # * 1 keeps it numeric so averages are not rounded to 0/1
}

process_tile <- function(tx, ty, id) {
  out <- file.path(TILE_DIR, sprintf("tile_%03d.parquet", id))
  if (file.exists(out)) return(invisible("skipped"))   # makes the loop resumable

  # Work on the tile plus a 10 km margin so the neighbour mean (below) is
  # correct at the tile edge; the margin is cropped off before saving.
  pad  <- P$nbr_m
  geo  <- tile_poly(tx, ty, pad)
  grid <- crop(tmpl, ext(tx - pad, tx + P$tile_m + pad, ty - pad, ty + P$tile_m + pad))
  core <- ext(tx, tx + P$tile_m, ty, ty + P$tile_m)

  # One raster with a layer per year for each variable
  stack_var <- function(key) {
    v <- VARS[[key]]
    s <- rast(lapply(YEARS, function(y) read_share(v, y, geo, grid, RECODE[[key]])))
    names(s) <- as.character(YEARS)
    s
  }
  cut_s  <- stack_var("cut")
  mpb_s  <- stack_var("mpb")
  burn_s <- stack_var("burn")
  pine_s <- read_share(VARS$pine, 2001, geo, grid, RECODE$pine)

  # Spillover exposure: mean infestation share within 10 km, excluding the
  # cell itself (centre weight set to zero, weights renormalised).
  w <- focalMat(grid, P$nbr_m, type = "circle")
  w[(nrow(w) + 1) / 2, (ncol(w) + 1) / 2] <- 0
  w <- w / sum(w)
  nbr_s <- focal(mpb_s, w = w, fun = "sum", na.rm = TRUE)

  # Raster layers -> long table (one row per cell-year), cropped to the core
  tab <- function(s, nm) {
    s <- crop(s, core)
    d <- values(s, dataframe = TRUE)      # keeps every cell, NA included
    d$cell_id <- cellFromXY(tmpl, xyFromCell(s, seq_len(ncell(s))))
    pivot_longer(d, -cell_id, names_to = "year", values_to = nm)
  }
  layers <- list(cut_share = cut_s, mpb_share = mpb_s,
                 burn_share = burn_s, nbr_share = nbr_s)
  df <- imap(layers, tab) |> reduce(left_join, by = c("cell_id", "year"))

  # Pine share is a single 2001 value per cell
  pc  <- crop(pine_s, core)
  ids <- cellFromXY(tmpl, xyFromCell(pc, seq_len(ncell(pc))))
  df <- df |>
    mutate(year = as.integer(year)) |>
    left_join(tibble(cell_id = ids, pine01 = values(pc)[, 1]), by = "cell_id") |>
    filter(!(is.na(cut_share) & is.na(mpb_share) & is.na(burn_share)))  # outside BC

  xy <- xyFromCell(tmpl, df$cell_id)
  df$x <- xy[, 1]
  df$y <- xy[, 2]
  write_parquet(df, out)
  invisible("done")
}

# Run all tiles. A failed tile prints its error and leaves no file, so
# re-running this loop retries only the missing ones.
for (i in seq_len(nrow(tiles))) {
  msg <- tryCatch(process_tile(tiles$tx[i], tiles$ty[i], tiles$id[i]),
                  error = function(e) paste("FAILED:", conditionMessage(e)))
  message(sprintf("tile %d of %d: %s", i, nrow(tiles), msg))
}


# ---- 3. Cleaning: lazy queries across all tiles ----------------------
ds <- open_dataset(TILE_DIR)   # points at the files; nothing is loaded yet

# One row per cell: its 2001-2005 baseline and its peak infestation over
# the whole period. Arrow runs this over the files and returns a small table.
cells <- ds |>
  mutate(early_cut  = if_else(year <= 2005, cut_share, 0),
         early_burn = if_else(year <= 2005, burn_share, 0),
         early_mpb  = if_else(year <= 2005, mpb_share, 0)) |>
  group_by(cell_id) |>
  summarise(base_cut  = sum(early_cut, na.rm = TRUE),
            base_burn = sum(early_burn, na.rm = TRUE),
            base_mpb  = max(early_mpb, na.rm = TRUE),
            peak_mpb  = max(mpb_share, na.rm = TRUE),
            pine01    = max(pine01, na.rm = TRUE),
            x = max(x), y = max(y)) |>
  collect()

# First year from 2006 on in which a cell's infestation share reaches tau;
# that year is the cell's cohort.
first_hit <- function(tau) {
  ds |>
    filter(year >= 2006, mpb_share >= tau) |>
    group_by(cell_id) |>
    summarise(cohort = min(year)) |>
    collect()
}

# Applies the sample rules in order and returns the cleaned panel plus a
# table of how many cells each rule removed (report it in the paper).
build_panel <- function(tau = P$tau, burn_max = P$burn_max, never_frac = P$never_frac) {
  a <- cells |>
    left_join(first_hit(tau), by = "cell_id") |>
    mutate(cohort = coalesce(cohort, 0L))          # 0 = never reaches tau
  b  <- filter(a,  base_mpb < tau)                 # not already infested in 2001-2005
  b2 <- filter(b,  base_cut > 0)                   # some logging history (drops ice, water, parks)
  b3 <- filter(b2, base_burn < burn_max)           # not heavily burned before treatment
  keep <- filter(b3, !is.na(pine01),               # did() cannot take missing covariates
                 cohort > 0 | peak_mpb < tau * never_frac)   # controls clearly uninfested
  attrition <- tibble(
    step = c("all cells", "not infested 2001-05", "some 2001-05 cutting",
             "low 2001-05 burn", "pine known, clean controls"),
    n = c(nrow(a), nrow(b), nrow(b2), nrow(b3), nrow(keep)))

  # Cell-level extras: coordinates for Conley errors, 50 km cluster blocks
  ll <- st_as_sf(keep, coords = c("x", "y"), crs = 3005) |>
    st_transform(4326) |> st_coordinates()
  keep$lon   <- ll[, 1]
  keep$lat   <- ll[, 2]
  keep$block <- as.integer(factor(paste(floor(keep$x / P$block_m),
                                        floor(keep$y / P$block_m))))

  # Pull the kept cells' yearly rows into memory; keep balanced cells only
  panel <- ds |>
    select(cell_id, year, cut_share, mpb_share, burn_share, nbr_share) |>
    inner_join(arrow_table(select(keep, cell_id)), by = "cell_id") |>
    collect() |>
    left_join(select(keep, cell_id, cohort, pine01, block, lon, lat), by = "cell_id") |>
    group_by(cell_id) |>
    filter(n() == length(YEARS), !anyNA(cut_share)) |>
    ungroup() |>
    mutate(treated   = as.integer(cohort > 0 & year >= cohort),
           cohort_sa = ifelse(cohort == 0, 10000, cohort))   # never-treated code for fixest
  list(panel = panel, attrition = attrition)
}


# ---- 4. Estimation -----------------------------------------------------
built <- build_panel()
panel <- built$panel
built$attrition                                  # sample-construction table for the paper
panel |> filter(year == 2006) |> count(cohort)   # cohort sizes (0 = never treated)

# 4a. Static two-way fixed effects: the benchmark, not the headline. Cell and
# year effects absorb fixed differences; errors are clustered on the blocks.
twfe0 <- feols(cut_share ~ treated | cell_id + year, data = panel, cluster = ~block)
# Adjusted version: pine share is fixed within a cell, so it enters only as
# an interaction with year (trends may differ by pine share).
twfe1 <- feols(cut_share ~ treated + i(year, pine01, ref = 2005) | cell_id + year,
               data = panel, cluster = ~block)

# 4b. Callaway-Sant'Anna: one clean effect for each cohort and year, using
# only never-treated cells as controls. The universal base period compares
# every year with g-1, which gives the usual event-study picture.
cs_fit <- function(dat, xf = ~ 1, y = "cut_share") {
  att_gt(yname = y, tname = "year", idname = "cell_id", gname = "cohort",
         xformla = xf, data = as.data.frame(dat),
         control_group = "nevertreated",
         est_method = "dr",       # doubly robust; only matters when xf has covariates
         base_period = "universal",
         clustervars = c("cell_id", "block"))   # must include idname
}

# att_gt gets slow with millions of rows. Keeping a random 20% of the
# never-treated cells (all treated cells stay) cuts run time and leaves
# the estimates valid; try frac = 1 for the final run if it finishes.
thin <- function(dat, frac = 0.2, seed = 1) {
  set.seed(seed)
  never <- dat |> filter(cohort == 0) |> distinct(cell_id) |>
    slice_sample(prop = frac)
  dat |> filter(cohort > 0 | cell_id %in% never$cell_id)
}
pt  <- thin(panel)
cs0 <- cs_fit(pt)                # unconditional
cs1 <- cs_fit(pt, ~ pine01)      # adjusted for 2001 pine share
summary(cs0)                     # includes the pre-trend test p-value

# Collapse the cohort-by-year effects. "dynamic" is the event-study plot,
# "group" is the headline (cohort-size weights), "simple" is a check.
es0 <- aggte(cs0, type = "dynamic", min_e = -5, max_e = 8, na.rm = TRUE)
es1 <- aggte(cs1, type = "dynamic", min_e = -5, max_e = 8, na.rm = TRUE)
ggdid(es0); ggdid(es1)
att0   <- aggte(cs0, type = "group", na.rm = TRUE)
att1   <- aggte(cs1, type = "group", na.rm = TRUE)
simple0 <- aggte(cs0, type = "simple", na.rm = TRUE)

# 4c. Sun-Abraham: the same idea as a regression, a second check on the
# negative-weight problem. cohort_sa = 10000 marks never-treated cells.
sa0 <- feols(cut_share ~ sunab(cohort_sa, year) | cell_id + year,
             data = panel, cluster = ~block)
sa1 <- feols(cut_share ~ sunab(cohort_sa, year) + i(year, pine01, ref = 2005) |
               cell_id + year, data = panel, cluster = ~block)
iplot(list(sa0, sa1))            # event-study plots, unconditional vs adjusted
sa_att <- function(m) {
  ct <- coeftable(summary(m, agg = "ATT"))      # one overall effect, row named ATT
  c(est = ct["ATT", "Estimate"], se = ct["ATT", "Std. Error"])
}

# 4d. Side-by-side table of every headline number
headline <- bind_rows(
  tibble(spec = "TWFE",              est = coef(twfe0)[["treated"]], se = se(twfe0)[["treated"]]),
  tibble(spec = "TWFE + pine",       est = coef(twfe1)[["treated"]], se = se(twfe1)[["treated"]]),
  tibble(spec = "Sun-Abraham",       est = sa_att(sa0)[["est"]],     se = sa_att(sa0)[["se"]]),
  tibble(spec = "Sun-Abraham + pine", est = sa_att(sa1)[["est"]],    se = sa_att(sa1)[["se"]]),
  tibble(spec = "CS group",          est = att0$overall.att,         se = att0$overall.se),
  tibble(spec = "CS group + pine",   est = att1$overall.att,         se = att1$overall.se))
headline


# ---- 5. Robustness -------------------------------------------------------
# 5a. Threshold sensitivity: rebuild the sample at each infestation
# threshold (this also moves the never-treated band) and re-run the headline.
sens <- map_dfr(c(0.05, 0.10, 0.25), function(tau) {
  d <- build_panel(tau = tau)$panel
  a <- aggte(cs_fit(thin(d), ~ pine01), type = "group", na.rm = TRUE)
  tibble(tau = tau, cells = n_distinct(d$cell_id),
         est = a$overall.att, se = a$overall.se)
})
sens

# 5b. Why TWFE is biased here: Goodman-Bacon decomposition on a random
# sample of cells (needs a balanced panel; install.packages("bacondecomp")).
library(bacondecomp)
set.seed(1)
ids  <- sample(unique(panel$cell_id), 3000)
bd   <- bacon(cut_share ~ treated, data = as.data.frame(filter(panel, cell_id %in% ids)),
              id_var = "cell_id", time_var = "year")
bd |> group_by(type) |> summarise(weight = sum(weight))   # weight on bad comparisons

# 5c. Spatial standard errors: Conley errors on a sample (slow on millions
# of rows). Cutoff is in km; lat and lon columns were built in build_panel.
samp <- filter(panel, cell_id %in% ids)
tw_s <- feols(cut_share ~ treated | cell_id + year, data = samp)
summary(tw_s, vcov = vcov_conley(tw_s, lat = "lat", lon = "lon", cutoff = 30))

# 5d. Spillover exposure term: neighbours' infestation share (nbr_share).
# A nonzero coefficient means treated cells also affect nearby cells' logging.
twfe_sp <- feols(cut_share ~ treated + nbr_share | cell_id + year,
                 data = panel, cluster = ~block)

# 5e. How much pretrend could the result survive? HonestDiD. Recipe: take
# the dynamic effects and their covariance, drop the reference year (-1),
# then bound the post-period effect relative to the pre-period deviations.
# (The covariance comes from influence functions and ignores block clustering.)
library(HonestDiD)
infl <- es0$inf.function$dynamic.inf.func.e
n    <- nrow(infl)
ref  <- which(es0$egt == -1)
V    <- (t(infl) %*% infl / (n * n))[-ref, -ref]
beta <- es0$att.egt[-ref]
hd <- createSensitivityResults_relativeMagnitudes(
  betahat = beta, sigma = V,
  numPrePeriods  = sum(es0$egt < -1),
  numPostPeriods = sum(es0$egt >= 0),
  Mbarvec = seq(0.5, 2, by = 0.5))
hd


# ---- 6. Fire aside -------------------------------------------------------
# Does infestation raise burning? Keep heavily burned cells here (burn_max =
# Inf), because fire is now the outcome rather than a nuisance.
fire_panel <- build_panel(burn_max = Inf)$panel |> thin()
fire <- aggte(cs_fit(fire_panel, y = "burn_share"), type = "group", na.rm = TRUE)
fire
