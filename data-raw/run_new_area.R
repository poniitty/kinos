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
base_dir    <- "/scratch/project_2018604/kinos"    # one folder per area: <base_dir>/<site>/ (snowman), .../<site>/kinos/ (kinos)
test_dir    <- "/scratch/project_2018604/kinos_testdata"   # the test dataset to share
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
                            base_landsat_dir = base_dir, workers = workers, process_workers = n_clusters)
image_df <- search_image_df(site_name = site, base_landsat_dir = base_dir)
calc_predictors(image_df, site_name = site, base_landsat_dir = base_dir)
classify_landsat(image_df, site_name = site, base_landsat_dir = base_dir, workers = workers - 1)

# ---- 1. Multi-year snow variables (written to <base_dir>/<site>/snow_variables.tif) -----------------
snow_vars <- calc_snow_variables(image_df, site_name = site, base_landsat_dir = base_dir, workers = workers)
plot(snow_vars[[c("scd", "melt", "ns", "scd_se")]])
table(image_df$tier)                     # how many Tier 1 and Tier 2 scenes

# ---- 2. kinos landscape and geolocation check -------------------------------------------------------
ls <- kinos_landscape(site, snowman_dir = base_dir, aoi = aoi,
                      settings = kinos_settings())    # e.g. kinos_settings(n_random = 2000)
# needs the raw images: run it before any images are removed (clean_kinos() refuses until it has run)
ls <- check_geolocation(ls, workers = workers)
g <- read_geolocation(ls)
table(paste(g$sensor, g$tier), ifelse(g$reason == "untested", "untested", ifelse(g$ok, "pass", "fail")))

# ---- 3. Weather -------------------------------------------------------------------------------------
cds_check_key()                          # stops with instructions if the CDS key is missing
# ERA5-Land, 1950 to the latest available day: one request per weather cell (cached). If the session
# stops, run the same line again: it continues with the queued requests.
ls <- get_weather(ls)
read_weather(ls)

# ---- 4. kinos steps -----------------------------------------------------------------------------------
ls <- sample_pixels(ls)
ls <- prepare_observations(ls)          # leaves out scenes that failed the geolocation check
ls <- prepare_weather(ls)
ls <- fit_snow_model(ls)
read.csv(file.path(ls$dir, "model", "cv.csv"))   # out-of-fold skill per fold
ls <- reconstruct_snow(ls)
ls <- snow_trends(ls)
ls <- map_snow(ls)                      # annual maps; validate_maps(ls) compares per-year and low-rank maps
# or all of 2-4 at once, skipping finished steps: ls <- run_kinos(ls)

annual <- read_annual(ls)               # pixel x year: melt-out, onset, snow-day sum
plot(terra::rast(file.path(ls$dir, "maps", "scd_annual.tif"))[[c("1990", "2025")]])

# ---- 5. Clean up, only when everything that needs the data is done (also ruska) ----------------------
clean_kinos(ls, c("intermediate", "imagery"))                  # lists what would be removed
# clean_kinos(ls, c("intermediate", "imagery"), dry_run = FALSE)

# ---- 6. Test dataset to share ------------------------------------------------------------------------
# Cropped to an 8 x 8 km window where snow-cover duration varies most. Add rows for more landscapes,
# and optionally an earlier snowpix run (snowpix_dir) and ruska's geometry.csv (ruska_geometry).
source("https://raw.githubusercontent.com/poniitty/kinos/main/data-raw/make_test_dataset.R")
sites <- data.frame(site = site, snowman_dir = base_dir, snowpix_dir = NA, ruska_geometry = NA)
make_test_dataset(sites, out_dir = test_dir, crop_km = 8, raw_images = TRUE, cores = n_clusters)
# Then fill in known_bad in test_dir/labels/<site>_scenes.csv for scenes you know are misplaced (and
# FALSE for Tier 2 scenes you know are fine), and re-pack: tar -czf testdata.tar.gz testdata
