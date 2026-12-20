# =====================================================================
# 02_import.R: 100 m map sheets -> one 1 km share raster per
# variable-year -> one wide table (a row per cell, a column per
# variable-year). Resumable: finished layers are skipped on re-run.
# The full provincial run takes several hours, mostly downloading.
# =====================================================================
source("R/00_setup.R")
sheets <- if (TEST) TEST_SHEETS else findblocks_bc()   # the test four, or all 89

# ---- 1. A 1 km grid aligned to the 100 m grid --------------------------
# Its edges sit on the raw grid's edges, so each 1 km cell is exactly 10 x 10
# raw pixels and a cell number means the same place in every file.
ref  <- load_layer(sheets[1], VARS$cut, 2001)
bb   <- st_bbox(st_transform(findblocks_bc(sheets, type = "sfc"), st_crs(crs(ref))))
o    <- origin(ref)
pad  <- 5000   # margin so pixels just outside the sheet outlines are never trimmed
snap <- function(v, o, f) f((v - o) / P$cell_m) * P$cell_m + o
tmpl <- rast(xmin = snap(bb[["xmin"]] - pad, o[1], floor), xmax = snap(bb[["xmax"]] + pad, o[1], ceiling),
             ymin = snap(bb[["ymin"]] - pad, o[2], floor), ymax = snap(bb[["ymax"]] + pad, o[2], ceiling),
             resolution = P$cell_m, crs = crs(ref))

# ---- 2. One sheet, one layer -> 1 km sums and pixel counts -------------
# Sums and counts, not means: a 1 km cell cut by a sheet border gets its
# pieces added exactly, and coastal cells average only their land pixels.
agg_sheet <- function(sheet, v, yr) {
  r <- load_layer(sheet, v, yr)
  f <- P$cell_m / res(r)[1]
  stopifnot(f == round(f))   # cell size must be a whole number of raw pixels
  r <- extend(r, align(ext(r), tmpl, snap = "out"))   # pad with NA to 1 km edges
  if (isTRUE(v$categorical)) {
    if (any(is.factor(r))) levels(r) <- NULL   # keep integer codes, not label text
    return(list(m = aggregate(r, f, fun = "modal", na.rm = TRUE)))
  }
  s <- aggregate(r, f, fun = "sum", na.rm = TRUE)
  n <- aggregate(!is.na(r), f, fun = "sum")
  list(s = ifel(is.na(s), 0, s), n = n)
}

# All sheets for one variable-year -> share raster on the common grid.
# If any sheet fails, nothing is written, so a gap can never pass silently.
layer_file <- function(key, yr) file.path(DIR$interim, sprintf("%s_%d.tif", key, yr))
build_layer <- function(key, yr) {
  out <- layer_file(key, yr)
  if (file.exists(out)) return("skipped")
  parts <- map(sheets, function(sh) {
    tryCatch(agg_sheet(sh, VARS[[key]], yr), error = function(e) conditionMessage(e))
  })
  bad <- !map_lgl(parts, is.list)
  if (any(bad)) stop(sprintf("%d sheet(s) failed, e.g. %s: %s",
                             sum(bad), sheets[bad][1], parts[bad][[1]]))
  if (isTRUE(VARS[[key]]$categorical)) {
    out_r <- mosaic(sprc(map(parts, "m")), fun = "first")   # most common class per cell
  } else {
    S <- mosaic(sprc(map(parts, "s")), fun = "sum")
    N <- mosaic(sprc(map(parts, "n")), fun = "sum")
    out_r <- ifel(N > 0, S / N, NA)
  }
  share <- extend(crop(out_r, tmpl), tmpl)
  writeRaster(share, out, overwrite = TRUE)
  "done"
}

jobs <- bind_rows(expand_grid(key = c("cut", "mpb", "burn"), yr = YEARS),
                  tibble(key = c("pine", "treed", "zone"), yr = 2001L))   # 2001 = file label for timeless layers
for (i in seq_len(nrow(jobs))) {
  t0  <- Sys.time()
  msg <- tryCatch(build_layer(jobs$key[i], jobs$yr[i]),
                  error = function(e) paste("FAILED:", conditionMessage(e)))
  message(sprintf("[%d/%d] %s %d: %s (%.1f min)", i, nrow(jobs), jobs$key[i], jobs$yr[i],
                  msg, as.numeric(difftime(Sys.time(), t0, units = "mins"))))
}
missing <- !file.exists(layer_file(jobs$key, jobs$yr))
if (any(missing)) stop(sum(missing), " layer(s) failed (see messages above). ",
                       "Re-run this script; finished layers are skipped.")

# ---- 3. Spillover exposure -----------------------------------------------
# Mean IBM share of the cells within P$nbr_m (18 km), excluding the cell itself.
# Dividing by the number of non-NA neighbours keeps coastal cells unbiased.
stack_of <- function(key, yrs = YEARS) {
  s <- rast(layer_file(key, yrs))
  names(s) <- paste0(key, "_", yrs)
  s
}
nbr_file <- file.path(DIR$interim, sprintf("nbr_%dm.tif", P$nbr_m))   # radius in the file name so a new radius rebuilds
if (!file.exists(nbr_file)) {
  mpb <- stack_of("mpb")
  w   <- (focalMat(mpb, P$nbr_m, type = "circle") > 0) * 1
  w[(nrow(w) + 1) / 2, (ncol(w) + 1) / 2] <- 0
  num <- focal(ifel(is.na(mpb), 0, mpb), w, fun = "sum", na.rm = TRUE)
  den <- focal(ifel(is.na(mpb), 0, 1),   w, fun = "sum", na.rm = TRUE)
  nbr <- mask(num / den, mpb)
  names(nbr) <- paste0("nbr_", YEARS)
  writeRaster(nbr, nbr_file, overwrite = TRUE)
}

# ---- 4. Wide table: one row per 1 km cell inside BC ------------------------
stk <- c(stack_of("cut"), stack_of("mpb"), stack_of("burn"), rast(nbr_file),
         stack_of("pine", 2001), stack_of("treed", 2001), stack_of("zone", 2001))
inside <- which(!is.na(values(stk[["cut_2001"]], mat = FALSE)))
xy     <- xyFromCell(stk, inside)
wide   <- bind_cols(tibble(cell_id = inside, x = xy[, 1], y = xy[, 2]),
                    as_tibble(terra::extract(stk, inside))) |>
  rename(pine01 = pine_2001, treed01 = treed_2001, zone = zone_2001)
write_parquet(wide, file.path(DIR$clean, "cells_wide.parquet"))
message(sprintf("wide table: %d cells x %d columns", nrow(wide), ncol(wide)))
