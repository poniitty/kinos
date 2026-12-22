test_that("box_sum matches a moving-window sum", {
  set.seed(3)
  x <- runif(12 * 17) > 0.6
  r <- terra::rast(nrows = 12, ncols = 17, xmin = 0, xmax = 17, ymin = 0, ymax = 12, crs = "EPSG:32633",
                   vals = as.numeric(x))
  ref <- terra::values(terra::focal(r, 5, sum, na.rm = TRUE, fillvalue = 0), mat = FALSE)
  expect_equal(box_sum(x, 12, 17, 2), ref)
})

test_that("shoreline splash is dropped only with snow-free land behind and open water", {
  nr <- 20; nc <- 20
  esalc <- matrix(2, nr, nc); esalc[, 1:8] <- 8               # sea in the 8 western columns
  sv <- terra::rast(nrows = nr, ncols = nc, xmin = 0, xmax = 600, ymin = 0, ymax = 600, crs = "EPSG:32633")
  sv <- c(terra::setValues(sv, as.vector(t(esalc))), terra::setValues(sv, 100))
  names(sv) <- c("esalc", "scd")
  so <- kinos_defaults()$observations
  sh <- shore_layers(sv, seq_len(nr * nc), so)
  expect_false(is.null(sh))
  shore_col <- 9:10                                             # within 2 px of the sea
  expect_true(all(matrix(sh$is_shore, nr, nc, byrow = TRUE)[, shore_col]))
  expect_false(any(matrix(sh$is_shore, nr, nc, byrow = TRUE)[, 12:20]))

  scene <- function(land_cls, sea_cls) {
    m <- matrix(land_cls, nr, nc); m[, 1:8] <- sea_cls; m[, shore_col] <- 3   # snow on the shore
    as.vector(t(m))
  }
  flag <- function(cl) matrix(shore_splash(cl, sh, nr, nc, so$shore_max_context_snow), nr, nc, byrow = TRUE)
  expect_true(all(flag(scene(1, 2))[3:18, shore_col]))          # bare land, open sea: splash
  expect_false(any(flag(scene(3, 2))[, shore_col]))             # snowy land behind: real snow
  expect_false(any(flag(scene(1, 3))[, shore_col]))             # ice / snow on the water: kept
  cl <- scene(1, 2); cl[!(seq_along(cl) %in% which(as.vector(t(col(matrix(0, nr, nc)))) %in% 1:10))] <- NA
  expect_false(any(flag(cl)[, shore_col]))                      # land behind cloudy: no evidence, kept
})

test_that("sea_distance finds large water, also beyond the raster via polygons", {
  r <- terra::rast(nrows = 40, ncols = 40, xmin = 0, xmax = 1200, ymin = 0, ymax = 1200, crs = "EPSG:32633")
  e <- matrix(2, 40, 40); e[, 1:5] <- 8; e[20:21, 30:31] <- 8            # sea on the west edge, a pond
  r <- terra::setValues(r, as.vector(t(e)))
  mc <- kinos_defaults()$maps; mc$sea_min_km2 <- 0.1   # small test raster: sea 0.18 km2, pond 0.004 km2
  d <- matrix(sea_distance(r, mc), 40, 40, byrow = TRUE)
  expect_equal(d[1, 6], 30); expect_equal(d[1, 1], 0)
  expect_gt(d[20, 32], 700)                                                 # the pond is not sea
  mc$sea_min_km2 <- Inf
  expect_null(suppressMessages(sea_distance(r, mc)))
  mc$sea_polygons <- sf::st_sf(geometry = sf::st_sfc(sf::st_polygon(list(rbind(c(1300, 0), c(2000, 0), c(2000, 1200), c(1300, 1200), c(1300, 0)))), crs = 32633))
  d2 <- matrix(sea_distance(r, mc), 40, 40, byrow = TRUE)
  expect_equal(d2[1, 40], 115, tolerance = 1)                               # cell centre 1185 m, coast 1300 m
})

test_that("the shore rule works on parallel workers, which do not load kinos", {
  skip_on_cran()
  nr <- 20; nc <- 20
  esalc <- matrix(2, nr, nc); esalc[, 1:8] <- 8
  sv <- terra::rast(nrows = nr, ncols = nc, xmin = 0, xmax = 600, ymin = 0, ymax = 600, crs = "EPSG:32633")
  sv <- c(terra::setValues(sv, as.vector(t(esalc))), terra::setValues(sv, 100))
  names(sv) <- c("esalc", "scd")
  so <- kinos_defaults()$observations
  sh <- shore_layers(sv, seq_len(nr * nc), so)
  m <- matrix(1, nr, nc); m[, 1:8] <- 2; m[, 9:10] <- 3
  cl <- as.vector(t(m))
  worker <- function(job, sh, nr, nc, ctx) sum(shore_splash(job, sh, nr, nc, ctx))
  seq1 <- run_parallel(list(cl, cl), worker, 1, sh = sh, nr = nr, nc = nc, ctx = so$shore_max_context_snow)
  par2 <- run_parallel(list(cl, cl), worker, 2, sh = sh, nr = nr, nc = nc, ctx = so$shore_max_context_snow,
                       helpers = c("shore_splash", "box_sum"))
  expect_equal(par2, seq1)
  expect_gt(seq1[[1]], 0)
  # without the helpers the workers fail: what made scenes drop out of prepare_observations()
  expect_error(run_parallel(list(cl, cl), worker, 2, sh = sh, nr = nr, nc = nc, ctx = so$shore_max_context_snow))
})

test_that("the splash test applies to the sea, not to lakes above sea level", {
  nr <- 20; nc <- 20
  esalc <- matrix(2, nr, nc); esalc[, 1:8] <- 8
  base <- terra::rast(nrows = nr, ncols = nc, xmin = 0, xmax = 600, ymin = 0, ymax = 600, crs = "EPSG:32633")
  mk <- function(water_el, land_el = 40) {
    el <- matrix(land_el, nr, nc); el[, 1:8] <- water_el
    sv <- c(terra::setValues(base, as.vector(t(esalc))), terra::setValues(base, 100),
            terra::setValues(base, as.vector(t(el))))
    names(sv) <- c("esalc", "scd", "elevation"); sv
  }
  so <- kinos_defaults()$observations
  expect_false(is.null(shore_layers(mk(0), seq_len(nr * nc), so)))          # sea: tested
  expect_null(shore_layers(mk(473, 480), seq_len(nr * nc), so))             # mountain lake: not tested
  expect_false(is.null(shore_layers(mk(NA, 3), seq_len(nr * nc), so)))      # no DEM on the water: the land next to it
  expect_false(is.null(shore_layers(mk(0, 60), seq_len(nr * nc), so)))      # cliff coast: still the sea
  so$shore_max_water_elev <- NULL
  expect_false(is.null(shore_layers(mk(473, 480), seq_len(nr * nc), so)))   # rule off: every large water body
})
