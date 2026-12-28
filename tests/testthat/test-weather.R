test_that("weather cells: overlapping valid cells, else the nearest", {
  g <- fake_grid()
  a <- fake_area()
  cl <- kinos:::select_cells(a, g, "era5land", min_land = 0)
  expect_gt(nrow(cl), 1)
  expect_equal(sum(cl$weight), 1)
  expect_true(all(abs(cl$lon - 20.85) < 0.25 & abs(cl$lat - 69.03) < 0.1))
  # no valid cell under the area: nearest valid cells
  under <- terra::cells(g, terra::vect(sf::st_buffer(sf::st_transform(a, 3067), 20000) |> sf::st_transform(4326)))[, 2]
  g2 <- fake_grid(na_cells = under)
  cl2 <- kinos:::select_cells(a, g2, "era5land", min_land = 0, n_nearest = 2)
  expect_equal(nrow(cl2), 2)
  expect_true(all(cl2$dist_km > 5))
  # ERA5 land fraction
  g3 <- fake_grid(res = 0.25); g3[["land"]] <- 0.3
  expect_error(kinos:::select_cells(a, g3, "era5", min_land = 0.5), "No valid")
})

test_that("hourly to daily: local solar days, hourly and accumulated amounts", {
  for (acc in c(FALSE, TRUE)) {
    d <- kinos:::hourly_to_daily(fake_hourly(accumulated = acc), lon = 0)
    expect_equal(unique(d$T), 2)
    expect_equal(unique(d$P), 24)
    expect_equal(unique(d$SW), 100)
    expect_equal(nrow(d), 4)                 # first day lacks the hour before 01 UTC
  }
  d <- kinos:::hourly_to_daily(fake_hourly(), lon = 150)    # UTC + 10 h
  expect_equal(range(d$date), as.Date(c("2020-01-02", "2020-01-05")))   # local days complete in the data
  expect_true(all(d$P == 24))
})

test_that("CDS csv downloads are read", {
  h <- fake_hourly()
  f <- tempfile(fileext = ".csv")
  utils::write.csv(data.frame(valid_time = format(h$time, "%Y-%m-%d %H:%M:%S"), latitude = 69, longitude = 20.8,
                              t2m = h$t2m, tp = h$tp, ssrd = h$ssrd), f, row.names = FALSE)
  x <- kinos:::read_cds_series(f)
  expect_equal(nrow(x), nrow(h))
  expect_equal(x$tp, h$tp)
})

test_that("the CDS job runner submits, polls, retries and resumes", {
  n_status <- 0
  calls <- new.env(); calls$fail_once <- TRUE
  api <- list(
    submit = function(dataset, inputs) paste0("job_", inputs$id),
    status = function(id) { n_status <<- n_status + 1
      if (id == "job_2" && calls$fail_once) { calls$fail_once <- FALSE; return("failed") }
      if (n_status %% 2) "running" else "successful" },
    download = function(id, dest) writeLines(id, dest),
    error = function(id) "boom")
  td <- tempfile(); dir.create(td)
  tasks <- data.frame(dest = file.path(td, paste0(1:3, ".txt")), dataset = "x")
  tasks$inputs <- lapply(1:3, function(i) list(id = i))
  op <- options(kinos.verbose = FALSE); on.exit(options(op))
  res <- kinos:::cds_run(tasks, file.path(td, "state.rds"), max_active = 2, poll = 0, api = api)
  expect_true(all(res$status == "done"))
  expect_equal(res$tries[2], 1L)
  expect_true(all(file.exists(tasks$dest)))
  # second run: nothing to do
  res2 <- kinos:::cds_run(tasks, file.path(td, "state.rds"), poll = 0,
                          api = list(submit = function(...) stop("should not submit")))
  expect_true(all(res2$status == "done"))
})

test_that("get_weather downloads missing days once and caches them", {
  op <- options(kinos.cache = tempfile("cache_"), kinos.grid_dir = tempfile("grid_"), kinos.verbose = FALSE)
  on.exit(options(op))
  dir.create(getOption("kinos.grid_dir"))
  terra::writeRaster(fake_grid(), file.path(getOption("kinos.grid_dir"), "era5land_grid.tif"))
  n_req <- 0
  options(kinos.cds_api = list(
    submit = function(dataset, inputs) { n_req <<- n_req + 1; paste(inputs$date, inputs$location$longitude, inputs$location$latitude) },
    status = function(id) "successful",
    download = function(id, dest) {
      p <- strsplit(id, " ")[[1]]; dd <- strsplit(p[1], "/")[[1]]
      h <- fake_hourly(dd[1], dd[2])
      utils::write.csv(data.frame(valid_time = format(h$time, "%Y-%m-%d %H:%M:%S"), t2m = h$t2m, tp = h$tp,
                                  ssrd = h$ssrd, u10 = 3, v10 = -4), dest, row.names = FALSE)
    },
    error = function(id) "boom"))
  on.exit(options(kinos.cds_api = NULL), add = TRUE)
  w <- get_weather(fake_area(), source = "era5land", years = c(2020, 2020), poll = 0)
  expect_s3_class(w, "kinos_weather")
  n1 <- n_req
  expect_equal(n1, nrow(w$cells))
  expect_equal(range(w$daily$date), as.Date(c("2020-01-01", "2020-12-31")))
  expect_true(all(w$daily$P == 24))
  expect_true(all(w$daily$WS == 5 & w$daily$DU == 0))                      # 5 m/s: no drift
  # again: all from the cache
  w2 <- get_weather(fake_area(), source = "era5land", years = c(2020, 2020), poll = 0)
  expect_equal(n_req, n1)
  expect_equal(nrow(w2$daily), nrow(w$daily))
  # a longer period: only the missing years are requested
  w3 <- get_weather(fake_area(), source = "era5land", years = c(2019, 2020), poll = 0)
  expect_equal(n_req, 2 * n1)
  expect_equal(min(w3$daily$date), as.Date("2019-01-01"))
})

test_that("weather from a daily raster archive", {
  op <- options(kinos.grid_dir = tempfile("grid_"), kinos.verbose = FALSE); on.exit(options(op))
  dir.create(getOption("kinos.grid_dir"))
  terra::writeRaster(fake_grid(res = 0.25, frac = TRUE), file.path(getOption("kinos.grid_dir"), "era5_grid.tif"))
  dir <- tempfile("era_"); dir.create(dir)
  g <- terra::rast(xmin = 19, xmax = 23, ymin = 68, ymax = 70, resolution = 0.25, crs = "EPSG:4326")
  for (y in 2019:2020) {
    dts <- seq(as.Date(sprintf("%d-01-01", y)), as.Date(sprintf("%d-12-31", y)), by = "day")
    for (v in c("t2m", "tp", "ssrd")) {
      r <- terra::rast(g, nlyrs = length(dts), vals = 1)
      terra::time(r) <- dts
      terra::writeRaster(r, file.path(dir, sprintf("ERA5_daily_%s_%d.tif", v, y)))
    }
  }
  vm <- era_var_map(T = list(pattern = "t2m", scale = 1, offset = -5), P = "tp", SW = list(pattern = "ssrd", scale = 50))
  w <- get_weather(fake_area(), source = "rasters", dir = dir, vars = vm, years = c(2020, 2020), poll = 0)
  expect_equal(range(w$daily$date), as.Date(c("2020-01-01", "2020-12-31")))
  expect_true(all(w$daily$T == -4 & w$daily$P == 1 & w$daily$SW == 50))
  expect_equal(sum(w$cells$weight), 1)
})

test_that("get_weather on landscapes writes their weather", {
  op <- options(kinos.cache = tempfile("cache_"), kinos.grid_dir = tempfile("grid_"), kinos.verbose = FALSE,
                kinos.cds_api = list(
                  submit = function(dataset, inputs) inputs$date,
                  status = function(id) "successful",
                  download = function(id, dest) {
                    dd <- strsplit(id, "/")[[1]]; h <- fake_hourly(dd[1], dd[2])
                    utils::write.csv(data.frame(valid_time = format(h$time, "%Y-%m-%d %H:%M:%S"), t2m = h$t2m,
                                                tp = h$tp, ssrd = h$ssrd, u10 = 3, v10 = -4), dest, row.names = FALSE) },
                  error = function(id) "boom"))
  on.exit(options(op))
  dir.create(getOption("kinos.grid_dir"))
  terra::writeRaster(fake_grid(), file.path(getOption("kinos.grid_dir"), "era5land_grid.tif"))
  base <- fake_snowman()
  ls <- kinos_landscape("testsite", base, tempfile("kinos_"), settings = kinos_settings(years = c(2020, 2020)))
  ls <- get_weather(ls, poll = 0)
  expect_true("weather" %in% names(ls$steps))
  w <- read_weather(ls)
  expect_s3_class(w, "kinos_weather")
  expect_equal(range(w$daily$date), as.Date(c("2020-01-01", "2020-12-31")))
  expect_equal(sum(w$cells$weight), 1)
  expect_output(print(w), "era5land")
})

test_that("accumulated precipitation is recognised where showers are rare and short", {
  set.seed(1)
  tm <- seq(as.POSIXct("2001-01-01 00:00", tz = "UTC"), by = "hour", length.out = 24 * 200)
  hr <- as.integer(format(tm, "%H", tz = "UTC")); ud <- cumsum(hr == 1)
  wet <- stats::runif(max(ud) + 1) < 0.3
  tp <- ifelse(wet[ud + 1] & hr %in% 12:13, 0.004 * stats::runif(length(tm), 0.5, 1.5), 0)       # two hours, every third day
  sw <- pmax(sin((hr - 4) / 12 * pi), 0) * (hr > 4 & hr < 16) * 2e6 * stats::runif(length(tm), 0.5, 1)
  h <- data.frame(time = tm, t2m = 280, tp = tp, ssrd = sw)
  a <- h; for (v in c("tp", "ssrd")) a[[v]] <- stats::ave(h[[v]], ud, FUN = cumsum)
  expect_false(is_accumulated(tm, h$tp)); expect_false(is_accumulated(tm, h$ssrd))
  expect_true(is_accumulated(tm, a$tp)); expect_true(is_accumulated(tm, a$ssrd))
  x <- hourly_to_daily(h, lon = 37); y <- hourly_to_daily(a, lon = 37)
  k <- intersect(x$date, y$date)
  expect_equal(y$P[match(k, y$date)], x$P[match(k, x$date)], tolerance = 1e-3)
  expect_equal(y$SW[match(k, y$date)], x$SW[match(k, x$date)], tolerance = 1e-3)
  # hardly any rain: the radiation decides
  h$tp <- ifelse(ud == 5 & hr == 12, 0.01, 0); a$tp <- stats::ave(h$tp, ud, FUN = cumsum)
  expect_equal(sum(hourly_to_daily(a, lon = 37)$P), 10, tolerance = 1e-6)
})

test_that("diffuse share: short and long days have their own curves", {
  # Erbs et al. (1982): kt 0.5, sunset hour angle below and above 81.4 degrees
  expect_equal(diffuse_share(0.5, 60, 1), 0.5687, tolerance = 1e-3)
  expect_equal(diffuse_share(0.5, 60, 172), 0.6083, tolerance = 1e-3)
  expect_equal(diffuse_share(0.9, 69, 172), 0.175)
  expect_true(all(diff(diffuse_share(seq(0.05, 0.7, 0.05), 69, 172)) < 0))
})

test_that("the job's CPUs set the default threads", {
  expect_true(default_threads() >= 1 && default_threads() <= 8)
  if (length(job_cpus())) expect_lte(default_threads(), length(job_cpus()))
})
