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
