# Synthetic inputs for the tests

# A snowman site folder with one classified image, a scene table and snow variables
fake_snowman <- function(base = tempfile("snowman_"), site = "testsite") {
  d <- file.path(base, site)
  dir.create(file.path(d, "classifications"), recursive = TRUE)
  dir.create(file.path(d, "imagery"))
  r <- terra::rast(nrows = 20, ncols = 20, xmin = 500000, xmax = 500600, ymin = 7650000, ymax = 7650600,
                   crs = "EPSG:32634")
  sv <- c(terra::setValues(r, runif(400, 150, 250)), terra::setValues(r, runif(400, 500, 900)),
          terra::setValues(r, sample(c(2, 3, 6), 400, TRUE)))
  names(sv) <- c("scd", "elevation", "esalc")
  terra::writeRaster(sv, file.path(d, "snow_variables.tif"))
  cl <- rep(terra::setValues(r, 1), 6); names(cl) <- c("class", "land", "water", "snow", "cloud", "artif")
  terra::writeRaster(cl, file.path(d, "classifications", "LC08_L2SP_196013_20200701_20200708_02_T1_100000GMT.tif"))
  utils::write.csv(data.frame(file = "LC08_L2SP_196013_20200701_20200708_02_T1_100000GMT.tif", date = "2020-07-01"),
                   file.path(d, "imagery", "lss_final.csv"), row.names = FALSE)
  base
}

# A reanalysis grid (layers land and elev) around 20.9 E, 69.0 N
fake_grid <- function(res = 0.1, na_cells = integer(0), frac = FALSE) {
  g <- terra::rast(xmin = 19, xmax = 23, ymin = 68, ymax = 70, resolution = res, crs = "EPSG:4326")
  land <- terra::setValues(g, if (frac) 1 else 1L)
  if (length(na_cells)) land[na_cells] <- NA
  elev <- terra::setValues(g, seq_len(terra::ncell(g)) %% 700)
  out <- c(land, elev); names(out) <- c("land", "elev")
  out
}

# A small area (about 6 x 6 km) in lon/lat
fake_area <- function(lon = 20.85, lat = 69.03, half = 0.03) {
  sf::st_as_sf(sf::st_as_sfc(sf::st_bbox(c(xmin = lon - half * 2, ymin = lat - half, xmax = lon + half * 2,
                                            ymax = lat + half), crs = sf::st_crs(4326))))
}

# Hourly CDS-like series: constant temperature, 1 mm of precipitation and 100 W/m2 every hour
fake_hourly <- function(from = "2020-01-01", to = "2020-01-05", accumulated = FALSE) {
  tm <- seq(as.POSIXct(paste(from, "00:00"), tz = "UTC"), as.POSIXct(paste(to, "23:00"), tz = "UTC"), by = "hour")
  tp <- rep(0.001, length(tm)); ssrd <- rep(100 * 3600, length(tm))
  if (accumulated) {    # ERA5-Land convention: accumulated from 00 UTC, value at 00 UTC = total of the previous day
    hr <- as.integer(format(tm, "%H", tz = "UTC")); h24 <- ifelse(hr == 0, 24, hr)
    tp <- tp * h24; ssrd <- ssrd * h24
  }
  data.frame(time = tm, t2m = 273.15 + 2, tp = tp, ssrd = ssrd)
}
