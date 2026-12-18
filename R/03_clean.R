# =====================================================================
# 03_clean.R: calibrate thresholds, apply sample rules, save the panel.
# =====================================================================
source("R/00_setup.R")
wide <- read_parquet(file.path(DIR$clean, "cells_wide.parquet"))

# ---- 1. Calibration: look at the distributions before fixing P ------------
# tau should sit where infestation is clearly "real" yet leaves enough treated
# cells per cohort; burn_max and cut_min likewise.
qs <- c(0.5, 0.75, 0.9, 0.95, 0.99)
print(rbind(
  peak_mpb  = quantile(rowMax(cols(wide, "mpb", YEARS)), qs, na.rm = TRUE),
  base_cut  = quantile(rowSums(cols(wide, "cut",  PRE), na.rm = TRUE), qs),
  base_burn = quantile(rowSums(cols(wide, "burn", PRE), na.rm = TRUE), qs)))

# ---- 2. Build the main sample ---------------------------------------------
# Zone diagnostic, built with the zone rule off: where do treated and control
# cells sit? Zones below zone_min_share of treated cells are dropped below.
zt <- build_panel(wide, zone_min_share = NA)$cells |>
  mutate(group = ifelse(cohort > 0, "treated", "control"), zone_name = BEC_ZONES[zone]) |>
  count(zone, zone_name, group) |>
  pivot_wider(names_from = group, values_from = n, values_fill = 0) |>
  mutate(treated_share = round(treated / sum(treated), 3)) |>
  arrange(desc(treated))
print(zt, n = Inf)
write.csv(zt, file.path(DIR$tab, "zones.csv"), row.names = FALSE)

built <- build_panel(wide)
print(built$attrition)              # sample-construction table for the paper
print(count(built$cells, cohort))   # cohort sizes; 0 = never treated

# Overlap check for the pine-adjusted runs: the doubly robust estimator needs
# controls across the range of pine shares that treated cells have. Treated
# cells above the controls' maximum (or with far more of their mass up there)
# have no comparable control, and did() warns "overlap condition violated".
ov <- built$cells |>
  mutate(group = ifelse(cohort > 0, "treated", "control")) |>
  group_by(group) |>
  summarise(n = n(), p10 = quantile(pine01, 0.10), p50 = median(pine01),
            p90 = quantile(pine01, 0.90), max = max(pine01))
print(ov)
ctrl_max <- max(built$cells$pine01[built$cells$cohort == 0])
cat(sprintf("treated cells with pine share above every control: %d of %d\n",
            sum(built$cells$pine01[built$cells$cohort > 0] > ctrl_max),
            sum(built$cells$cohort > 0)))
write.csv(ov, file.path(DIR$tab, "pine_overlap.csv"), row.names = FALSE)

write.csv(built$attrition, file.path(DIR$tab, "attrition.csv"), row.names = FALSE)
write.csv(count(built$cells, cohort), file.path(DIR$tab, "cohort_sizes.csv"), row.names = FALSE)
write_parquet(built$panel, file.path(DIR$clean, "panel_main.parquet"))

# ---- 3. Map of the sample (BC Albers, EPSG:3005) ---------------------------------
# Green = control (never treated), red = treated, white = dropped or outside BC.
# Drawn as a raster, so cells have no borders. The outline is traced from the
# data's own BC mask, so it needs no extra download and matches the grid exactly.
g      <- rast(file.path(DIR$interim, "cut_2001.tif"))
status <- init(rast(g), NA)
status[built$cells$cell_id] <- ifelse(built$cells$cohort > 0, 2, 1)
levels(status) <- data.frame(id = 1:2, group = c("Control", "Treated"))   # short labels fit the legend
outline <- as.polygons(ifel(is.na(g), NA, 1))
if (!same.crs(status, "EPSG:3005")) {
  status  <- project(status, "EPSG:3005", method = "near")
  outline <- project(outline, "EPSG:3005")
}
png(file.path(DIR$fig, "sample_map.png"), width = 2400, height = 2400, res = 300)
plot(status, col = c("forestgreen", "red3"), axes = FALSE, box = FALSE,
     maxcell = ncell(status),   # draw every cell; terra would otherwise downsample
     main = sprintf("Sample cells, tau = %.2f (%d control, %d treated)", P$tau,
                    sum(built$cells$cohort == 0), sum(built$cells$cohort > 0)))
lines(outline, col = "black", lwd = 0.6)

# Magnifier: a small circle near Charlotte Lake (Chilcotin), redrawn MAG$zoom
# times larger over empty map space to the south-west, so readers can see the
# individual 1 km x 1 km cells the analysis runs on. Placement was checked
# against the main sample: the inset covers no sample cells. Main run only
# (the test sheets do not reach Charlotte Lake).
if (!TEST) {
  MAG <- list(lonlat    = c(-125.32, 52.196),  # Charlotte Lake, BC Geographical Names
              shift_km  = c(12, 0),            # nudge east so the circle holds sample cells
              r_km      = 15,                  # radius of the small circle
              zoom      = 10,                  # magnification
              offset_km = c(-440, -260))       # inset centre relative to the small circle
  lake <- crds(project(vect(matrix(MAG$lonlat, 1), crs = "EPSG:4326"), "EPSG:3005"))
  cx <- lake[1, 1] + MAG$shift_km[1] * 1000
  cy <- lake[1, 2] + MAG$shift_km[2] * 1000
  r  <- MAG$r_km * 1000
  R  <- r * MAG$zoom
  ix <- cx + MAG$offset_km[1] * 1000
  iy <- cy + MAG$offset_km[2] * 1000
  circ <- function(x, y, rad) {
    t <- seq(0, 2 * pi, length.out = 361)
    cbind(x + rad * cos(t), y + rad * sin(t))
  }
  op <- par(xpd = NA)
  lines(circ(cx, cy, r), lwd = 0.8)

  # Connectors: the two outer tangent lines between the small and large circle
  L  <- sqrt((ix - cx)^2 + (iy - cy)^2)
  th <- atan2(iy - cy, ix - cx)
  ph <- th + c(1, -1) * acos((R - r) / L)
  segments(cx - r * cos(ph), cy - r * sin(ph), ix - R * cos(ph), iy - R * sin(ph), lwd = 0.8)

  # Inset: blank disc, then every sample cell lying wholly inside the small
  # circle, moved and scaled by zoom (base rect() avoids terra re-plotting quirks)
  polygon(circ(ix, iy, R), col = "white", border = NA)
  k   <- res(g)[1]
  xy  <- xyFromCell(g, built$cells$cell_id)
  dx  <- xy[, 1] - cx
  dy  <- xy[, 2] - cy
  inC <- (abs(dx) + k / 2)^2 + (abs(dy) + k / 2)^2 < r^2
  ux  <- ix + dx[inC] * MAG$zoom
  uy  <- iy + dy[inC] * MAG$zoom
  h   <- k / 2 * MAG$zoom
  rect(ux - h, uy - h, ux + h, uy + h, border = NA,
       col = ifelse(built$cells$cohort[inC] > 0, "red3", "forestgreen"))

  # Grid of the real 1 km cell edges, clipped to the inset circle
  ex <- seq(xmin(g) + ceiling((cx - r - xmin(g)) / k) * k, cx + r, by = k)
  ey <- seq(ymin(g) + ceiling((cy - r - ymin(g)) / k) * k, cy + r, by = k)
  u  <- (ex - cx) * MAG$zoom; hh <- sqrt(pmax(R^2 - u^2, 0))
  segments(ix + u, iy - hh, ix + u, iy + hh, col = "grey65", lwd = 0.25)
  u  <- (ey - cy) * MAG$zoom; hh <- sqrt(pmax(R^2 - u^2, 0))
  segments(ix - hh, iy + u, ix + hh, iy + u, col = "grey65", lwd = 0.25)

  lines(circ(ix, iy, R), lwd = 1.2)
  text(ix, iy - R, "Each square is one 1 km x 1 km cell",
       pos = 1, cex = 0.7)
  par(op)
}
dev.off()
