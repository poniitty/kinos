test_that("the terrain-shading match finds a known displacement", {
  skip_if_not_installed("terra")
  set.seed(3)
  n <- 200
  r <- terra::rast(nrows = n, ncols = n, xmin = 500000, xmax = 500000 + 30 * n, ymin = 7600000,
                   ymax = 7600000 + 30 * n, crs = "EPSG:32634")
  z <- terra::rast(r); terra::values(z) <- stats::rnorm(n * n)
  for (i in 1:4) z <- terra::focal(z, 7, mean, na.rm = TRUE)
  z <- z * 3000 + 600
  d <- tempfile("terr"); dir.create(d)
  terra::writeRaster(z, file.path(d, "COPDEM.tif"))
  sp <- list(elev = 25, az = 170)
  sl <- terra::terrain(z, "slope", unit = "radians"); as <- terra::terrain(z, "aspect", unit = "radians")
  ci <- cos((90 - sp$elev) * pi / 180) * cos(sl) + sin((90 - sp$elev) * pi / 180) * sin(sl) * cos(sp$az * pi / 180 - as)
  # the scene's content is 15 columns east and 8 rows north of its place
  M <- matrix(terra::values(ci, mat = FALSE), n, n, byrow = TRUE)
  sx <- 15; sy <- -8
  S <- matrix(NA_real_, n, n)
  rr <- seq_len(n); cc <- seq_len(n)
  S[rr[rr + sy >= 1 & rr + sy <= n] + sy, cc[cc + sx >= 1 & cc + sx <= n] + sx] <- M[rr[rr + sy >= 1 & rr + sy <= n], cc[cc + sx >= 1 & cc + sx <= n]]
  S <- S + matrix(stats::rnorm(n * n, 0, 0.05), n, n)
  img <- c(terra::rast(r, vals = as.vector(t(S))), terra::rast(r, vals = as.vector(t(S))))
  names(img) <- c("SR_B2", "SR_B4")
  cls <- c(terra::rast(r, vals = 100), terra::rast(r, vals = 0)); names(cls) <- c("snow", "cloud")
  terra::writeRaster(img, file.path(d, "img.tif")); terra::writeRaster(cls, file.path(d, "cls.tif"))
  job <- list(img = file.path(d, "img.tif"), cls = file.path(d, "cls.tif"), oli = FALSE, sun_elev = sp$elev, sun_az = sp$az)
  o <- kinos:::geo_shade_scene(job, file.path(d, "COPDEM.tif"), max_far = 40, max_shift = 3)
  expect_equal(c(o$sh_dx, o$sh_dy), c(sx, sy))
  expect_gt(o$sh_best, 0.5)
  expect_gt(o$sh_z, 8)
  expect_lt(abs(o$sh_r0), 0.3)
  expect_equal(o$sh_band, "green")
  expect_equal(kinos:::site_dem(dirname(file.path(d, "x"))), NULL)
})

test_that("the sun position is right", {
  p <- kinos:::sun_position(as.POSIXct("2024-06-21 10:00:00", tz = "UTC"), 20.8, 69.05)
  expect_equal(p$elev, 44.3, tolerance = 0.01)
  expect_equal(p$az, 169, tolerance = 0.01)   # about 0.6 h before solar noon: about 10 degrees east of south
})
