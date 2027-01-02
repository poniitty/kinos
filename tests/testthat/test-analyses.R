test_that("the analyses and the summary run on a synthetic landscape", {
  skip_if_not_installed("lightgbm")
  skip_on_cran()
  fs <- fake_site()
  ls <- suppressMessages(sample_pixels(fs$ls))
  # a scene in the scene table without a classification file is listed with its reason, not dropped silently
  tab <- utils::read.csv(ls$scene_table)
  extra <- tab[1, ]; extra$file <- "not_classified.tif"; extra$date <- "2000-07-01"
  utils::write.csv(rbind(tab, extra), ls$scene_table, row.names = FALSE)
  ls <- suppressMessages(prepare_observations(ls))
  qc <- utils::read.csv(file.path(ls$dir, "results", "diagnostics", "scenes_qc.csv"))
  expect_equal(nrow(qc), nrow(tab) + 1)
  expect_equal(qc$reason[qc$file == "not_classified.tif"], "no classification file")
  expect_true(all(qc$reason[qc$keep] == "kept") && all(qc$n_obs[!qc$keep] == 0) && all(qc$n_obs[qc$keep] > 0))
  expect_equal(sum(qc$keep), ls$steps$observations$n_scenes)
  ls <- suppressMessages(prepare_weather(ls))
  ls <- suppressMessages(fit_snow_model(ls))
  ls <- suppressMessages(reconstruct_snow(ls))
  expect_equal(length(daily_years(ls, "recon")), 12)
  P <- read_daily_snow(ls, "recon", 2000)
  expect_equal(dim(P), c(150, 366))
  expect_true(all(P[, 1:365] >= 0 & P[, 1:365] <= 1))
  im <- suppressMessages(image_sensitivity(ls, k = c(1, 4), n_years = 2, n_draws = 2, n_pixels = 60))
  expect_equal(im$summary$k, c(0, 1, 4))
  expect_true(all(diff(im$summary$scd_err_smooth) <= 1e-12))
  expect_true(file.exists(file.path(ls$dir, "results", "diagnostics", "image_sensitivity.png")))
  expect_equal(nrow(im$years), 12)
  ls <- suppressMessages(model_daily(ls))
  expect_true(length(daily_years(ls, "model")) >= 20)
  # a new model and a new reconstruction do not keep the daily series of earlier ones
  store_daily(ls$dir, "recon", 1950, P)                         # a year that had images in an earlier run
  ls <- suppressMessages(fit_snow_model(ls))
  expect_length(daily_years(ls, "model"), 0)
  ls <- suppressMessages(reconstruct_snow(ls))
  expect_equal(length(daily_years(ls, "recon")), 12)
  ls <- suppressMessages(model_daily(ls))
  expect_true(length(daily_years(ls, "model")) >= 20)
  ls <- suppressMessages(snow_trends(ls))

  # a pixel without a lasting snow season in any image year (coastal lowland) while all other pixels
  # are seasonal: it is seasonal with all years absent (flag 1), not an error
  fr <- kinos:::rfile(ls, "annual_recon.csv.gz")
  rc0 <- utils::read.csv(gzfile(fr)); rc <- rc0
  p1 <- rc$pix[1]; rc$sdd[rc$pix == p1] <- NA; rc$onset[rc$pix == p1] <- NA
  rc$sdd[rc$sdd >= 367 & !is.na(rc$sdd)] <- 300
  con <- gzfile(fr, "w"); utils::write.csv(rc, con, row.names = FALSE); close(con)
  expect_no_error(suppressMessages(snow_trends(ls)))
  pt <- utils::read.csv(file.path(ls$dir, "results", "pixel_trends.csv"))
  expect_equal(pt$persistence_recon[pt$pix == p1], "seasonal")
  expect_equal(pt$survive_recon_share[pt$pix == p1], 0)
  expect_equal(pt$absent_recon_share[pt$pix == p1], 1)
  expect_equal(pt$trend_flag_recon[pt$pix == p1], 1)
  expect_true(is.na(pt$sdd_recon_trend[pt$pix == p1]))
  expect_false(is.na(pt$scd_recon_trend[pt$pix == p1]))
  con <- gzfile(fr, "w"); utils::write.csv(rc0, con, row.names = FALSE); close(con)
  ls <- suppressMessages(snow_trends(ls))

  # one sensor only: nothing to compare, but the trends of images and model stand beside each other
  suppressMessages(sensor_effects(ls))
  st <- read.csv(file.path(ls$dir, "results", "diagnostics", "sensor_trends.csv"))
  expect_equal(st$metric, c("sdd", "scd"))
  expect_equal(st$difference, st$recon_trend - st$model_trend, tolerance = 1e-6)
  expect_true(all(st$sensor_part == 0) && all(is.na(st$sensor_part_se) | st$sensor_part_se == 0))
  # a sensor whose labels show more snow (half of the scenes until 2003, none later) delays the melt of the
  # early years: a trend towards earlier melt-out that is not real
  fo <- file.path(ls$dir, "obs.rds"); fs2 <- file.path(ls$dir, "scenes.rds"); o0 <- readRDS(fo); s0 <- readRDS(fs2)
  o <- o0; s2 <- s0; etm <- as.integer(format(as.Date(s2$date), "%Y")) <= 2003 & seq_len(nrow(s2)) %% 2 == 0
  s2$file <- paste0(ifelse(etm, "LE07", "LC08"), substring(s2$file, 5))
  k <- o$scene %in% s2$scene[etm]; o$y[k] <- pmin(1, o$y[k] + 0.25)
  saveRDS(o, fo); saveRDS(s2, fs2)
  l2 <- ls; l2$settings$model$sensor_pairs <- list(ETM = list(ref = "OLI", years = c(1995, 2003)))
  l2$settings$model$sensor_min_scenes <- 3; l2$settings$model$sensor_min_scene_obs <- 5
  suppressMessages(sensor_effects(l2))
  se <- read.csv(file.path(ls$dir, "results", "diagnostics", "sensor_effects.csv"))
  st <- read.csv(file.path(ls$dir, "results", "diagnostics", "sensor_trends.csv"))
  expect_gt(se$level_raw[se$group == "ETM"], 0)
  expect_true(st$sensor_part[st$metric == "sdd"] < 0 && all(st$sensor_part_se > 0))
  saveRDS(o0, fo); saveRDS(s0, fs2); kinos:::save_landscape(ls)
  # the model against the images alone
  rl <- read.csv(file.path(ls$dir, "results", "diagnostics", "reliability.csv"))
  expect_gt(rl$image_r[rl$metric == "sdd"], 0.5)
  expect_true(is.na(rl$image_r[rl$metric == "scd"]))

  lsn <- suppressMessages(landscape_snow(ls))
  sca <- read.csv(gzfile(file.path(ls$dir, "results", "landscape_sca_daily.csv.gz")))
  expect_equal(min(sca$hyear), 1986); expect_equal(max(sca$hyear), 2006)
  expect_true(all(sca$sca >= 0 & sca$sca <= 1 & sca$se >= 0))
  expect_true(all(c("model", "recon") %in% sca$source))
  # before the images the model error is added to the sampling error
  expect_gt(mean(sca$se[sca$source == "model"]), mean(sca$se[sca$source == "recon"]))
  expect_false(anyDuplicated(sca$date) > 0)
  a <- lsn$annual[lsn$annual$series == "recon", ]
  # the landscape's snow days are the weighted mean of the pixels' snow days
  an <- read_annual(ls, "recon"); px <- read_pixels(ls); w <- design_weights(px)
  sd2000 <- sum(w * an$scd[an$hyear == 2000][match(px$pix, an$pix[an$hyear == 2000])])
  expect_equal(a$snow_days[a$hyear == 2000], sd2000, tolerance = 2)
  expect_true(all(c("combined", "recon", "model") %in% lsn$trends$series))
  expect_true(all(c("sen_per_decade", "sen_lo", "sen_hi", "mk_z") %in% names(lsn$trends)))

  co <- suppressMessages(snow_continuity(ls, "recon", map = FALSE))
  expect_equal(nrow(co$pixels), nrow(read_pixels(ls)))
  expect_true(all(co$pixels$cont >= 0 & co$pixels$cont <= 1, na.rm = TRUE))
  expect_true(co$summary$class %in% c("continuous", "intermittent", "ephemeral"))
  expect_equal(co$summary$share_continuous + co$summary$share_intermittent + co$summary$share_ephemeral, 1, tolerance = 1e-8)
  expect_true(file.exists(file.path(ls$dir, "results", "continuity_summary_recon.csv")))

  cc <- suppressMessages(climate_controls(ls, "combined"))
  expect_true(nrow(cc$pixels) > 50)
  s <- cc$pixels$winter_share + cc$pixels$spring_share
  expect_true(all(abs(s - 1) < 1e-6))                    # Shapley shares add up to R2
  ci <- suppressMessages(climate_controls(ls, "images", min_years = 6))
  expect_true(file.exists(file.path(ls$dir, "results", "climate_controls_summary_images.csv")))
  expect_equal(read.csv(file.path(ls$dir, "results", "climate_controls_summary.csv"))$series, "combined")
  expect_null(suppressMessages(climate_controls(ls, "images", min_years = 100)))   # too few years: left out, no error
  ex <- suppressMessages(thermal_exposure(ls, "recon"))
  p <- ex$pixels
  expect_true(all(p$mean_gdd_free <= p$mean_gdd_all + 1e-6))
  expect_equal(p$trend_gdd_free, p$gdd_free_climate + p$gdd_free_snow + p$gdd_free_interaction, tolerance = 1e-8)
  rl <- read.csv(file.path(ls$dir, "results", "diagnostics", "reliability.csv"))
  expect_true(all(rl$model_ok & rl$season_ok))                    # the synthetic snow: everything is reported
  wc <- suppressMessages(wind_climate(ls))
  expect_equal(wc$summary$prevailing_drift_from, 225, tolerance = 5)       # image years 1995-2006: south-west
  expect_equal(wc$change$change[1], -45, tolerance = 8)                     # turned from west
  expect_true(wc$summary$changed)
  expect_equal(sum(wc$rose$image_years), 1, tolerance = 1e-8)
  # a calm landscape: no wind that could move snow, in all years or in those before the images
  calm <- function(years) { w <- read_weather(ls); k <- as.integer(format(as.Date(w$daily$date), "%Y")) %in% years
    w$daily$DU[k] <- 0; w$daily$DV[k] <- 0
    testthat::with_mocked_bindings(suppressMessages(wind_climate(ls)), read_weather = function(...) w, .package = "kinos") }
  w0 <- calm(1900:2100)
  expect_true(is.na(w0$summary$prevailing_drift_from)); expect_true(all(is.na(w0$rose$image_years)))
  expect_true(all(is.na(w0$change$change[c(1, 3)]))); expect_true(is.finite(w0$change$change[2]))
  expect_false(any(suppressMessages(terrain_predictors(ls))$shelter_weighted))
  w1 <- calm(1900:1994)          # (the first image year, 1995, begins in the autumn of 1994)
  expect_true(is.na(w1$change$change[3])); expect_equal(w1$summary$prevailing_drift_from, 225, tolerance = 5)
  wc <- suppressMessages(wind_climate(ls))
  tp <- suppressMessages(terrain_predictors(ls))
  expect_true(all(tp$shelter_weighted))
  expect_true(all(tp$sky_view > 0 & tp$sky_view <= 1))
  dr <- suppressMessages(snow_drivers(ls, "typical", plot = TRUE))
  expect_true(all(c("sdd", "scd") %in% dr$fit$response))
  expect_true("elevation" %in% dr$importance$term)
  expect_true(all(dr$fit$cv_r2 <= 1, na.rm = TRUE))
  expect_true(file.exists(file.path(ls$dir, "results", "drivers", "figures", "snow_drivers_typical_scd.png")))
  dt <- suppressMessages(snow_drivers(ls, "trend", plot = FALSE))
  expect_true("typical" %in% dt$screening$term)                            # the pixel's own mean, for change
  dv <- suppressMessages(snow_drivers(ls, "variability", plot = FALSE))
  pxd <- read.csv(file.path(ls$dir, "results", "drivers", "snow_drivers_pixels.csv"))
  expect_true(all(c("typical_scd", "trend_scd", "variability_scd", "wind_shelter") %in% names(pxd)))
  kn <- suppressMessages(kinos_summary(ls))
  expect_true(file.exists(file.path(ls$dir, "summary", "README.md")))
  expect_true("reliability" %in% kn$section)
  expect_true(all(c("sdd_trend_se", "scd_trend_se") %in% kn$metric[kn$section == "pixel_trends"]))
  expect_true(all(kn$value[kn$section == "pixel_trends" & grepl("trend_se$", kn$metric)] > 0))
  expect_true(all(c("sdd_sensor_trend", "sdd_images_minus_model_trend", "sdd_image_r") %in% kn$metric))

  # where the model is not trusted and the snow comes and goes, the steps leave things out without failing
  ls_u <- ls; ls_u$settings$reliability <- list(min_model_r = 1.01, max_ephemeral_share = -1, scd_min_scenes = 19)
  kinos:::save_landscape(ls_u)
  rel <- suppressMessages(assess_reliability(ls_u))
  expect_false(any(rel$metrics$model_ok)); expect_false(rel$season_ok)
  an <- read_annual(ls_u, "combined")
  expect_true(all(is.na(an$sdd)) && all(is.na(an$onset)))
  expect_true(all(an$hyear[is.finite(an$scd)] %in% rel$years$hyear[rel$years$scd_ok]))
  expect_true(any(is.finite(an$scd)))
  expect_gt(sum(is.finite(read_annual(ls_u, "combined", reliable = FALSE)$sdd)), 0)
  suppressMessages({
    snow_trends(ls_u); landscape_snow(ls_u); snow_continuity(ls_u, "recon", map = FALSE)
    thermal_exposure(ls_u, "recon"); thermal_exposure(ls_u, "model"); climate_controls(ls_u, "combined")
    expect_null(snow_sensitivity(ls_u)); expect_null(attribute_trends(ls_u, c(1986, 2007)))
    snow_drivers(ls_u, "typical", plot = FALSE)
    kn_u <- kinos_summary(ls_u)
  })
  pt <- read.csv(file.path(ls$dir, "results", "pixel_trends.csv"))
  expect_true(all(is.na(pt$sdd_combined_trend)) && all(is.na(pt$scd_model_trend)))
  la <- read.csv(file.path(ls$dir, "results", "landscape_annual.csv"))
  expect_false(any(la$series == "model")); expect_true(all(is.na(la$melt50)))
  expect_equal(kn_u$value[kn_u$section == "reliability" & kn_u$metric == "sdd_reported"], 0)
  # back to the defaults for the rest of the test
  ls$settings$reliability <- NULL; kinos:::save_landscape(ls)
  suppressMessages({ assess_reliability(ls); snow_trends(ls); landscape_snow(ls); climate_controls(ls, "combined") })
  expect_true(file.exists(file.path(ls$dir, "results", "climate_controls_pixels.csv")))
  expect_false(dir.exists(file.path(ls$dir, "analyses")))
  # run_kinos(): an analysis without enough data (15 years with a melt-out here: twelve image years) is left out with
  # a message, one that fails (here on purpose) is named and repeated later, and the others and the summary are made
  for (st in c("geolocation", "maps")) ls <- kinos:::mark_done(ls, st)
  unlink(file.path(ls$dir, "results", c("exposure_summary_model.csv", "continuity_summary_recon.csv")))
  local({
    testthat::local_mocked_bindings(thermal_exposure = function(ls, series = "recon", ...) if (series == "recon") stop("on purpose"),
                                    .package = "kinos")
    out <- NULL
    w <- testthat::capture_warnings(out <- utils::capture.output(l3 <- run_kinos(ls, redo = "summary", maps = FALSE), type = "message"))
    expect_true(any(grepl("thermal_exposure\\(\\) failed: on purpose", w)))
    expect_false(any(grepl("climate_controls|snow_continuity|snow_drivers|wind_climate", w)))
    expect_true(any(grepl("climate controls of melt-out \\(recon\\) left out: 0 pixels with 15 years", out)))
    expect_null(l3$steps$summary)
  })
  expect_false(file.exists(file.path(ls$dir, "results", "climate_controls_summary.csv")))
  expect_true(file.exists(file.path(ls$dir, "results", "continuity_summary_recon.csv")))
  suppressMessages(run_kinos(ls, maps = FALSE))                              # the analyses again, nothing before them
  expect_true(file.exists(file.path(ls$dir, "results", "exposure_summary_model.csv")))
  ls <- kinos:::load_landscape(ls$dir)
  expect_false(is.null(ls$steps$summary))
  expect_null(suppressMessages(thermal_exposure(ls, "recon", period = c(2000, 2004))))   # too few years: left out, no error
  suppressMessages({ climate_controls(ls, "combined"); thermal_exposure(ls, "recon"); kinos_summary(ls) })
  r <- downscale_weather(ls, as.Date(c("2000-06-01", "2000-06-02")))
  expect_equal(terra::nlyr(r), 4)
  z <- terra::values(terra::rast(ls$snow_vars)$elevation, mat = FALSE)
  tv <- terra::values(r[["T_2000-06-01"]], mat = FALSE)
  expect_equal(stats::coef(stats::lm(tv ~ z))[[2]], ls$settings$weather$lapse_rate, tolerance = 1e-6)
  cl <- suppressMessages(clean_kinos(ls, "work"))
  expect_true(any(grepl("features.rds", cl$path)) && any(grepl("daily", cl$path)))
  expect_false(any(grepl("results|summary", cl$path) & !grepl("annual_model_folds", cl$path)))
  fin <- suppressMessages(clean_kinos(ls, "final", dry_run = FALSE))
  expect_true(any(grepl("weather", fin$path)) && any(grepl("geolocation.csv", fin$path)))
  expect_setequal(list.files(ls$dir), c("kinos.rds", "pixels.rds", "results", "summary"))
  expect_true(nrow(read_annual(ls, "recon")) > 0)
  expect_equal(nrow(read_pixels(ls)), 150)
  expect_true(all(c("landscape", "landscape_snow", "climate_controls", "thermal_exposure", "wind", "snow_drivers") %in% kn$section))
  tab <- read.csv(gzfile(file.path(ls$dir, "summary", "pixels.csv.gz")))
  expect_equal(nrow(tab), 150)
  all_kn <- collect_summaries(ls$dir)
  expect_equal(nrow(attr(all_kn, "wide")), 1)

})

test_that("the regression across pixels copes with few pixels and with predictors that say the same", {
  set.seed(1)
  n <- 60; z <- stats::rnorm(n); a <- stats::rnorm(n)
  X <- cbind(elevation = z, slope = a, height = 3 * z + 2, level = 1)
  r <- kinos:::wls_std(2 * z - a + stats::rnorm(n, 0, 0.1), X, rep(1, n), rep(1:20, 3))
  expect_equal(r$predictor, c("elevation", "slope"))                          # one of the collinear pair, not the constant
  expect_equal(r$coef_per_sd, c(2 * stats::sd(z), -stats::sd(a)), tolerance = 0.05)
  expect_null(kinos:::wls_std(z[1:20], X[1:20, ], rep(1, 20), rep(1:10, 2)))
  expect_null(kinos:::wls_std(z, X[, "level", drop = FALSE], rep(1, n), rep(1:20, 3)))
  expect_equal(kinos:::quintile(rep(5, 8)), rep(1L, 8))
  expect_equal(kinos:::quintile(1:10), rep(1:5, each = 2))
})
