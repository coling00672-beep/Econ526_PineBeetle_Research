# =====================================================================
# 01_pilot.R: inspect the raw layers on one map sheet before building
# anything. Read the printed output; nothing here feeds later scripts.
# =====================================================================
source("R/00_setup.R")

# ---- 1. What layers exist? -------------------------------------------
for (co in c("cutblocks", "fids", "nfdb", "pine")) {
  cat("\n=====", co, "=====\n")
  print(listdata_bc(collection = co, verbose = 1))
}

# ---- 2. One central-interior sheet (093G, Prince George), 2008 -------
# load_layer() (in functions.R) is the same reader 02_import.R uses.
sheet <- "093G"
pr <- list(cut  = load_layer(sheet, VARS$cut,  2008),
           mpb  = load_layer(sheet, VARS$mpb,  2008),
           burn = load_layer(sheet, VARS$burn, 2008),
           pine = load_layer(sheet, VARS$pine, 2001))

# Same grid for every layer? Expect resolution 100, identical origins, EPSG 3005.
for (nm in names(pr)) {
  cat(nm, ": res", res(pr[[nm]])[1], "| origin", origin(pr[[nm]]),
      "| crs", crs(pr[[nm]], describe = TRUE)$code, "\n")
}
# Every layer should lie within [0, 1] with NA outside BC.
print(do.call(rbind, lapply(pr, global, fun = c("min", "max", "notNA"), na.rm = TRUE)))

# Share of pixels at each value: IBM_mid should pile up at class midpoints.
cat("\nMost common IBM_mid values (100 m):\n")
fq <- freq(pr$mpb, digits = 3)
print(head(fq[order(-fq$count), ], 10))

png(file.path(DIR$fig, "pilot_093G.png"), width = 2000, height = 500)
par(mfrow = c(1, 4))
for (nm in names(pr)) plot(pr[[nm]], main = paste(nm, "sheet 093G"))
dev.off()

# ---- 3. Do neighbouring sheets overlap? ------------------------------
# 02_import.R adds pixel sums and counts across sheets, so an overlap only
# double-weights edge pixels. 0 means the sheets tile cleanly.
nb <- load_layer("093H", VARS$cut, 2008)   # the sheet east of 093G
tryCatch({
  ov   <- terra::intersect(ext(pr$cut), ext(nb))
  both <- !is.na(crop(pr$cut, ov)) & !is.na(crop(nb, ov))
  cat("\npixels covered by both sheets:", global(both, "sum", na.rm = TRUE)[[1]], "\n")
}, error = function(e) cat("\nsheets do not overlap (", conditionMessage(e), ")\n"))

# ---- 4. Disk estimate ------------------------------------------------
# Full import: 89 sheets x (3 variables x 18 years + 3 pine layers).
f  <- list.files(DIR$raw, recursive = TRUE, full.names = TRUE, pattern = "\\.tif$")
gb <- sum(file.size(f)) / 1e9
cat(sprintf("\ncached: %d files, %.2f GB; rough full need: %.0f GB\n",
            length(f), gb, gb / length(f) * 89 * 57))
