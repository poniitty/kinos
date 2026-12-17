test_that("settings are changed by group or by unique name", {
  s <- kinos_settings()
  expect_s3_class(s, "kinos_settings")
  expect_equal(s$pixels$n_random, 1000)
  s <- kinos_settings(n_random = 2000, weather = list(source = "era5"), seed = 5)
  expect_equal(s$pixels$n_random, 2000)
  expect_equal(s$weather$source, "era5")
  expect_equal(s$weather$band_m, 25)               # rest of the group kept
  expect_equal(s$seed, 5)
  expect_error(kinos_settings(no_such = 1), "Unknown setting")
  expect_error(kinos_settings(weather = list(nope = 1)), "Unknown setting")
  s <- kinos_settings(esalc_buffer_classes = 8)
  expect_equal(s$pixels$esalc_buffer_classes, 8)
  s <- kinos_settings(glacier_polygons = NULL)
  expect_true("glacier_polygons" %in% names(s$pixels))
})

test_that("hydrological years and days", {
  d <- as.Date(c("2020-08-31", "2020-09-01", "2021-03-01"))
  expect_equal(kinos:::hydro_year(d, 9), c(2020L, 2021L, 2021L))
  expect_equal(kinos:::hydro_day(d, 9), c(366L, 1L, 182L))
  expect_equal(kinos:::hydro_year(d, 1), c(2020L, 2020L, 2021L))
})
