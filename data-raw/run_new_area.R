# ==========================================================================
# run_new_area.R
#
# A new landscape from scratch with snowman + kinos, and a test dataset made from it.
# Run step by step in an RStudio session on Roihu.
#
# Once before the first run:
#   pak::pak(c("poniitty/snowman", "poniitty/kinos"))
#   CDS key for the weather (see ?kinos::cds_check_key): a free account at
#   https://cds.climate.copernicus.eu, then CDSAPI_KEY=<token> in ~/.Renviron (restart R), and accept
#   the licences of "ERA5-Land hourly time-series data from 1950 to present" and "ERA5-Land hourly
#   data from 1950 to present" (the second is used once, for the land mask and elevation of the grid).
# ==========================================================================
library(snowman)
library(kinos)
library(terra)
library(sf)
library(dplyr)

# ---- Settings ---------------------------------------------------------------------------------------
polys <- st_read("/projappl/project_2003061/project_2003061/repos/global_snow_trends/aoi/study_areas_polygons_600.gpkg")

site        <- "kilpisjarvi"                                    # site name (snowman and kinos)
snowman_dir <- "/scratch/project_2018604/kinos/snowman"          # snowman's base directory for Landsat
kinos_dir   <- "/scratch/project_2018604/kinos/kinos"            # kinos outputs (one folder per landscape)
test_dir    <- "/scratch/project_2018604/kinos/testdata"         # the test dataset to share
workers     <- future::availableCores()
memmax      <- 3
n_clusters  <- future::availableCores()

options(kinos.cache = "/scratch/project_2018604/kinos/cache")   # downloaded weather, shared by all landscapes
terraOptions(memmax = memmax)
aoi <- polys |> filter(name == site)
stopifnot(nrow(aoi) == 1)

# ---- 0. Imagery with snowman (once per landscape) ---------------------------------------------------
image_df <- extract_landsat(aoi = aoi, site_name = site, aoi_size = 5,
                            start_date = "1984-01-01", end_date = "2026-12-31", months = 1:12,
                            sats = c("LT04", "LT05", "LE07", "LC08", "LC09"), minclouds = 90,
                            base_landsat_dir = snowman_dir, workers = workers, process_workers = n_clusters)
image_df <- search_image_df(site_name = site, base_landsat_dir = snowman_dir)
calc_predictors(image_df, site_name = site, base_landsat_dir = snowman_dir)
classify_landsat(image_df, site_name = site, base_landsat_dir = snowman_dir, workers = workers - 1)

# ---- 1. Multi-year snow variables (kinos needs scd, elevation and esalc from them) ------------------
snow_vars <- calc_snow_variables(image_df, site_name = site, base_landsat_dir = snowman_dir, workers = workers)
writeRaster(snow_vars, file.path(snowman_dir, site, "snow_vars.tif"), overwrite = TRUE, datatype = "FLT4S")
plot(snow_vars[[c("scd", "melt", "ns", "scd_se")]])

table(image_df$tier)                     # how many Tier 1 and Tier 2 scenes
table(format(as.Date(image_df$date), "%m"), image_df$tier)

# ---- 2. kinos landscape and weather -----------------------------------------------------------------
cds_check_key()                          # stops with instructions if the CDS key is missing
ls <- kinos_landscape(site, snowman_dir = snowman_dir, out_dir = kinos_dir, aoi = aoi,
                      settings = kinos_settings())    # e.g. kinos_settings(n_random = 2000)
ls

# ERA5-Land, 1950 to the latest available day: one request per weather cell. The first run also
# downloads the ERA5-Land grid (land mask and elevation) once into the cache. Requests queue at the
# CDS; if the session stops, run the same line again: it continues with the queued requests.
ls <- get_weather(ls)
w <- read_weather(ls)
w                                         # the weather cells and the period

# quick check: annual mean temperature, precipitation sum and radiation per cell
w$daily$year <- as.integer(format(w$daily$date, "%Y"))
yr <- w$daily |> group_by(cell_id, year) |>
  summarise(T = mean(T), P = sum(P), SW = mean(SW), n = n(), .groups = "drop") |> filter(n >= 365)
par(mfrow = c(1, 3))
for (v in c("T", "P", "SW")) {
  plot(NULL, xlim = range(yr$year), ylim = range(yr[[v]]), xlab = "", ylab = v, main = v)
  for (cl in unique(yr$cell_id)) with(yr[yr$cell_id == cl, ], lines(year, get(v), col = match(cl, unique(yr$cell_id))))
}
par(mfrow = c(1, 1))

# ---- 3. Test dataset to share ------------------------------------------------------------------------
# Cropped to an 8 x 8 km window where snow-cover duration varies most. Add rows for more landscapes,
# and optionally an earlier snowpix run (snowpix_dir) and ruska's geometry.csv (ruska_geometry).
source("https://raw.githubusercontent.com/poniitty/kinos/main/data-raw/make_test_dataset.R")
sites <- data.frame(site = site, snowman_dir = snowman_dir, kinos_dir = kinos_dir,
                    snowpix_dir = NA, ruska_geometry = NA)
make_test_dataset(sites, out_dir = test_dir, crop_km = 8, raw_images = TRUE, cores = n_clusters)
# Then fill in known_bad in test_dir/labels/<site>_scenes.csv for scenes you know are misplaced (and
# FALSE for Tier 2 scenes you know are fine), and re-pack: tar -czf testdata.tar.gz testdata
