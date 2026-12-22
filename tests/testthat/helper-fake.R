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

# A whole synthetic landscape: snowman site (snow variables, classified scenes, scene table) and kinos
# weather, with snow cover from a known degree-day snowpack. Returns list(ls, truth) where truth gives
# the true melt-out day per pixel cell and hydrological year.
fake_site <- function(base = tempfile("kinos_site_"), site = "synth", years = 1995:2006, n = 30,
                      weather_from = "1985-01-01", weather_to = "2007-08-31", bad_scene = TRUE) {
  set.seed(42)
  d <- file.path(base, site)
  dir.create(file.path(d, "classifications"), recursive = TRUE); dir.create(file.path(d, "imagery"))
  r <- terra::rast(nrows = n, ncols = n, xmin = 480000, xmax = 480000 + 30 * n, ymin = 7660000,
                   ymax = 7660000 + 30 * n, crs = "EPSG:32634")
  xy <- terra::xyFromCell(r, seq_len(terra::ncell(r)))
  elev <- 500 + 400 * (xy[, 1] - 480000) / (30 * n) + 60 * sin(xy[, 2] / 120)
  north <- cos(xy[, 2] / 120)
  # weather (one cell at 700 m)
  dates <- seq(as.Date(weather_from), as.Date(weather_to), by = "day")
  doy <- as.integer(format(dates, "%j"))
  yr_anom <- stats::rnorm(length(unique(format(dates, "%Y"))), 0, 1.2)[match(format(dates, "%Y"), unique(format(dates, "%Y")))]
  Tw <- -3 - 11 * cos(2 * pi * (doy - 20) / 365) + yr_anom + stats::rnorm(length(dates), 0, 2)
  Pw <- stats::rexp(length(dates), 1 / 1.6)
  SW <- pmax(5, 120 - 110 * cos(2 * pi * (doy - 172) / 365))
  # truth: daily snowpack per cell
  Tc <- outer(Tw, rep(1, length(elev))) + outer(rep(1, length(dates)), -0.0065 * (elev - 700))
  snowf <- outer(Pw, rep(1, length(elev))) * stats::plogis((1 - Tc) / 0.6)
  ddf <- 3 + 1.5 * (1 - north)
  swe <- matrix(0, length(dates), length(elev)); s <- numeric(length(elev))
  for (t in seq_along(dates)) { s <- pmax(0, s + snowf[t, ] - ddf * pmax(Tc[t, ], 0)); swe[t, ] <- s }
  snow <- swe > 5
  # snow variables
  scd <- colSums(snow[dates >= as.Date("1995-09-01"), ]) / (sum(dates >= as.Date("1995-09-01")) / 365)
  sv <- c(terra::setValues(r, scd), terra::setValues(r, elev), terra::setValues(r, rep(3, terra::ncell(r))))
  names(sv) <- c("scd", "elevation", "esalc")
  terra::writeRaster(sv, file.path(d, "snow_variables.tif"))
  # scenes every 16 days in the hydrological years
  sd <- dates[dates >= as.Date(sprintf("%d-09-01", min(years) - 1)) & dates <= as.Date(sprintf("%d-08-31", max(years)))]
  sd <- sd[seq(1, length(sd), by = 16)]
  sd <- sd[!as.integer(format(sd, "%m")) %in% c(12, 1)]           # polar night
  files <- sprintf("LT05_L2SP_196013_%s_20200101_02_T1_100000GMT.tif", format(sd, "%Y%m%d"))
  for (k in seq_along(sd)) {
    sn <- snow[match(sd[k], dates), ]
    cloud <- stats::runif(1) < 0.3
    cl <- if (cloud) stats::runif(length(sn)) < 0.5 else rep(FALSE, length(sn))
    class <- ifelse(cl, 4, ifelse(sn, 3, 1))
    pr_snow <- ifelse(cl, 0, ifelse(sn, 95, 5)); pr_land <- ifelse(cl, 0, 100 - pr_snow)
    lay <- c(terra::setValues(r, class), terra::setValues(r, pr_land), terra::setValues(r, 0),
             terra::setValues(r, pr_snow), terra::setValues(r, ifelse(cl, 100, 0)), terra::setValues(r, 0))
    names(lay) <- c("class", "land", "water", "snow", "cloud", "artif")
    terra::writeRaster(lay, file.path(d, "classifications", files[k]), datatype = "INT1U")
  }
  tab <- data.frame(file = files, date = sd, tier = "T1", satid = "LT05")
  utils::write.csv(tab, file.path(d, "imagery", "lss_final.csv"), row.names = FALSE)
  # kinos landscape and its weather
  s <- kinos_settings(n_random = 150, n_clusters = 5, thin_step = 1, late_tail = list(quantile = 0.95, n = 10),
                      model = list(n_folds = 3, max_rounds = 300, early_stop = 20,
                                   lgb_params = list(objective = "cross_entropy", learning_rate = 0.1, num_leaves = 15,
                                                     min_data_in_leaf = 20, feature_fraction = 0.8, bagging_fraction = 0.8,
                                                     bagging_freq = 5, lambda_l2 = 1, verbose = -1)),
                      assim = list(fixed = c(pixel_sd = 0.8, ell_scale = 1)),
                      maps = list(n_rounds = 50, n_components = 3), threads = 1)
  ls <- kinos_landscape(site, snowman_dir = base, settings = s)
  dir.create(file.path(ls$dir, "weather"))
  utils::write.csv(data.frame(cell_id = "c1", lon = 20.6, lat = 69.1, elev = 700, land = 1, weight = 1, dist_km = 1),
                   file.path(ls$dir, "weather", "cells.csv"), row.names = FALSE)
  # 10 m wind (deterministic, no random numbers: the rest of the site stays as it was): drift from the
  # west before 1995, from the south-west after
  nd <- length(dates); k <- seq_len(nd)
  wfrom <- ifelse(as.integer(format(dates, "%Y")) < 1995, 270, 225) + 30 * sin(k * 1.7)
  wsp <- pmax(0.5, 7 + 3 * sin(k * 2.3))
  U <- -wsp * sin(wfrom * pi / 180); V <- -wsp * cos(wfrom * pi / 180)
  q <- pmax(wsp - 5, 0)^3 / wsp
  write_csv_gz(data.frame(cell_id = "c1", date = dates, T = Tw, P = Pw, SW = SW, U = U, V = V, WS = wsp,
                          DU = U * q, DV = V * q), file.path(ls$dir, "weather", "daily.csv.gz"))
  ls <- mark_done(ls, "weather", source = "test", from = min(dates), to = max(dates))
  if (bad_scene) {
    g <- data.frame(file = files, date = sd, sensor = "LT05", tier = "T1", r0 = 0.8, ok = TRUE, reason = "",
                    shift_x = 0L, shift_y = 0L)
    g$ok[5] <- FALSE; g$r0[5] <- 0.05
    utils::write.csv(g, file.path(ls$dir, "geolocation.csv"), row.names = FALSE)
    ls <- mark_done(ls, "geolocation")
  }
  # true melt-out per cell and hydrological year (first day of the summer snow-free period)
  hy <- hydro_year(dates, 9L)
  truth <- do.call(rbind, lapply(sort(unique(hy[hy %in% years])), function(y) {
    k <- which(hy == y)
    data.frame(cell = seq_along(elev), hyear = y, sdd = apply(snow[k, , drop = FALSE], 2, function(v)
      snow_season(v, 10)[2]))
  }))
  list(ls = ls, truth = truth, bad_file = if (bad_scene) files[5] else NA)
}
