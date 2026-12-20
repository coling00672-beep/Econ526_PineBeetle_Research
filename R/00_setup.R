# =====================================================================
# 00_setup.R: packages, folders, parameters, layer names.
# Sourced at the top of every other script; all paths are relative to the
# project root.
# =====================================================================
# Explicit time zone: the Windows default name is not recognised by R.
Sys.setenv(TZ = "America/Vancouver")

suppressPackageStartupMessages({
  library(rasterbc)   # downloads and caches the 100 m map sheets from FRDR
  library(terra)      # raster work
  library(sf)         # map-sheet polygons, coordinate conversion
  library(dplyr); library(tidyr); library(purrr)
  library(arrow)      # parquet files
})

# TEST = TRUE runs the pipeline on four adjoining map sheets around Prince
# George, writing to separate test folders; FALSE runs the full province.
TEST        <- FALSE
TEST_SHEETS <- c("093B", "093G", "093H", "093J")

# Design parameters, read by every downstream script.
P <- list(
  tau        = 0.10,   # IBM_mid share at which a cell counts as treated
  never_frac = 0.5,    # never-treated: peak share stays below tau * never_frac
  cut_min    = 0,      # keep cells whose 2001-2005 summed cut share exceeds this
  burn_max   = 0.05,   # drop cells whose 2001-2005 summed burn share reaches this
  cell_m     = 1000,   # analysis cell, metres; must be a multiple of 100
  # Spillover radius. Aukema et al. (2008, Ecography 31:348-358): outbreaks on the
  # Chilcotin Plateau, BC, correlated with outbreaks within 18 km the same year.
  nbr_m      = 18000,  # spillover radius, metres
  # Far-controls test: drop never-treated cells within this distance of any
  # infested cell. 0 = all controls; 6 and 18 km from Aukema et al. (2008: 6 km
  # over the previous two years, 18 km same year); 40 km is a deliberately wide
  # buffer aimed at salvage displacement, which no literature value pins down.
  buffer_km  = c(0, 6, 18, 40),
  # Minimum cohort size; smaller cohorts give unstable cohort-level
  # estimates. 0 = keep all.
  min_cohort = 50,
  # Keep only BEC zones holding at least this share of treated cells, so
  # controls come from the same forest types as treated cells. NA = off.
  zone_min_share = 0.01,
  block_m    = 50000,  # side of the cluster blocks, metres
  # Seed for the Callaway-Sant'Anna multiplier bootstrap, set inside cs_fit()
  # and agg_cs() so standard errors reproduce regardless of run order.
  seed       = 526,

  # ---- Specification switches ------------------------------------------
  # Defaults give the main specification; 03b_diagnostics.R varies them one
  # at a time.
  # "asymmetric": treated cells must stay below tau in 2001-05 (controls below
  # tau * never_frac in every year). "symmetric": treated cells must also stay
  # below tau * never_frac in 2001-05, so a clean pre-period means the same
  # thing for both groups.
  pre_rule      = "asymmetric",
  # "cell": keep cells with some 2001-05 logging in the cell itself.
  # "neighbourhood": keep cells with some 2001-05 logging within nbhd_km, which
  # still screens out parks and unloggable forest without selecting on the
  # cell's own pre-period outcome.
  sample_rule   = "neighbourhood", # "cell" or "neighbourhood"
  nbhd_km       = 2,
  # Years before the recorded treatment year in which firms may already react.
  # 1 is motivated by survey lag: aerial surveys record red trees, which turn
  # red about a year after attack.
  anticipation  = 1,
  # "nevertreated" or "notyettreated" (cells infested later serve as controls
  # until they are infested themselves).
  control_group = "nevertreated"
)
YEARS <- 2001:2018
PRE   <- 2001:2005
POST  <- 2006:2018

out <- if (TEST) "test" else "main"
DIR <- list(raw     = "data/raw",   # downloads are shared, so test sheets are reused later
            # Cell size is in the folder name: a different size builds new
            # files instead of silently reusing old ones (02 skips existing files).
            interim = file.path("data", out, sprintf("interim_%dm", P$cell_m)),
            clean   = file.path("data", out, sprintf("clean_%dm", P$cell_m)),
            fig     = file.path("output", out, "figures"),
            tab     = file.path("output", out, "tables"),
            log     = "output/logs")
invisible(lapply(DIR, dir.create, recursive = TRUE, showWarnings = FALSE))

# rasterbc caches every downloaded sheet in data/raw and never downloads it twice.
datadir_bc(normalizePath(DIR$raw), quiet = TRUE)
terraOptions(tempdir = normalizePath(DIR$interim), progress = 0)


# Layers. When varname has several entries, their 100 m values are multiplied;
# scale converts each to 0-1.
#   harvest : share of the pixel lost to harvest that year (fraction of cell area)
#   IBM_mid : severity-weighted share of the pixel killed by mountain pine beetle.
#             Using it, not "any IBM polygon", stops trace damage counting as
#             infestation and smooths the 2004 change in severity classes.
#   fire    : share of the pixel inside a fire perimeter that year
#   pine    : treed % of cell x needleleaf % of treed x pine % of needleleaf
#             = pine share of the whole cell (2001)
#   treed   : treed share of the cell (2001); kept for a possible "loggable
#             forest" sample rule
VARS <- list(
  cut   = list(collection = "cutblocks", varname = "harvest", scale = 1),
  mpb   = list(collection = "fids",      varname = "IBM_mid", scale = 1),
  burn  = list(collection = "nfdb",      varname = "fire",    scale = 1),
  pine  = list(collection = "pine", varname = c("vegTreed", "needle", "pinusTotal"), scale = 100),
  treed = list(collection = "pine", varname = "vegTreed", scale = 100),
  # BEC zone: categorical and has no year, so each 1 km cell takes the most
  # common zone among its 100 m pixels instead of an average.
  zone  = list(collection = "bgcz", varname = "zone", scale = 1,
               categorical = TRUE, timeless = TRUE)
)

# Zone codes index the alphabetical list of BEC zone abbreviations
# (rasterbc_src documentation); names are used for reporting only.
BEC_ZONES <- c("BAFA", "BG", "BWBS", "CDF", "CMA", "CWH", "ESSF", "ICH", "IDF",
               "IMA", "MH", "MS", "PP", "SBPS", "SBS", "SWB")

# Validate layer names against the rasterbc catalogue before any import.
# The fire layer's name is undocumented: if "fire" is absent and the
# collection has a single layer, that layer is used.
names_in <- function(co) {
  x <- listdata_bc(collection = co, verbose = 0)
  if (!is.data.frame(x)) x <- if (!is.null(x[[co]])) x[[co]] else x[[1]]
  rownames(x)
}
for (k in names(VARS)) {
  avail <- names_in(VARS[[k]]$collection)
  if (k == "burn" && !("fire" %in% avail) && length(avail) == 1) VARS$burn$varname <- avail
  miss <- setdiff(VARS[[k]]$varname, avail)
  if (length(miss)) stop(sprintf("VARS$%s: '%s' not in collection '%s'. Available: %s",
                                 k, paste(miss, collapse = "', '"), VARS[[k]]$collection,
                                 paste(avail, collapse = ", ")))
}

source("R/functions.R")
