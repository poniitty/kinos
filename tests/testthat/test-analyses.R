test_that("the analyses and the summary run on a synthetic landscape", {
  skip_if_not_installed("lightgbm")
  skip_on_cran()
  fs <- fake_site()
  ls <- suppressMessages(sample_pixels(fs$ls))
  ls <- suppressMessages(prepare_observations(ls))
  ls <- suppressMessages(prepare_weather(ls))
  ls <- suppressMessages(fit_snow_model(ls))
  ls <- suppressMessages(reconstruct_snow(ls))
  expect_equal(length(daily_years(ls, "recon")), 12)
  P <- read_daily_snow(ls, "recon", 2000)
  expect_equal(dim(P), c(150, 366))
  expect_true(all(P[, 1:365] >= 0 & P[, 1:365] <= 1))
  ls <- suppressMessages(model_daily(ls))
  expect_true(length(daily_years(ls, "model")) >= 20)
  ls <- suppressMessages(snow_trends(ls))

  lsn <- suppressMessages(landscape_snow(ls))
  a <- lsn$annual[lsn$annual$series == "recon", ]
  # the landscape's snow days are the weighted mean of the pixels' snow days
  an <- read_annual(ls, "recon"); px <- read_pixels(ls); w <- design_weights(px)
  sd2000 <- sum(w * an$scd[an$hyear == 2000][match(px$pix, an$pix[an$hyear == 2000])])
  expect_equal(a$snow_days[a$hyear == 2000], sd2000, tolerance = 2)
  expect_true(all(c("combined", "recon", "model") %in% lsn$trends$series))

  cc <- suppressMessages(climate_controls(ls, "combined"))
  expect_true(nrow(cc$pixels) > 50)
  s <- cc$pixels$winter_share + cc$pixels$spring_share
  expect_true(all(abs(s - 1) < 1e-6))                    # Shapley shares add up to R2
  ex <- suppressMessages(thermal_exposure(ls, "recon"))
  p <- ex$pixels
  expect_true(all(p$mean_gdd_free <= p$mean_gdd_all + 1e-6))
  expect_equal(p$trend_gdd_free, p$gdd_free_climate + p$gdd_free_snow + p$gdd_free_interaction, tolerance = 1e-8)
  ch <- suppressMessages(change_controls(ls))
  expect_true(all(c("sdd_trend", "scd_iav") %in% unique(ch$relations$response)))
  kn <- suppressMessages(kinos_summary(ls))
  expect_true(file.exists(file.path(ls$dir, "summary", "README.md")))
  expect_true(all(c("landscape", "landscape_snow", "climate_controls", "thermal_exposure", "change_controls") %in% kn$section))
  tab <- read.csv(gzfile(file.path(ls$dir, "summary", "pixels.csv.gz")))
  expect_equal(nrow(tab), 150)
  all_kn <- collect_summaries(ls$dir)
  expect_equal(nrow(attr(all_kn, "wide")), 1)

  r <- downscale_weather(ls, as.Date(c("2000-06-01", "2000-06-02")))
  expect_equal(terra::nlyr(r), 4)
  z <- terra::values(terra::rast(ls$snow_vars)$elevation, mat = FALSE)
  tv <- terra::values(r[["T_2000-06-01"]], mat = FALSE)
  expect_equal(stats::coef(stats::lm(tv ~ z))[[2]], ls$settings$weather$lapse_rate, tolerance = 1e-6)
})
