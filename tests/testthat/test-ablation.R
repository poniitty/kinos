test_that("the ablation index adds sunshine and dry air that fade below 0 degC", {
  Tb <- matrix(c(-20, -4, 0, 5), 4, 2); pdd <- pmax(Tb, 0)
  SW <- c(200, 200, 200, 200); VPD <- matrix(0.5, 4, 2)
  sw <- list(ablation_sw = 0, ablation_vpd = 0)
  expect_identical(ablation_index(Tb, pdd, SW, VPD, sw), pdd)            # degree days alone
  sw <- list(ablation_sw = 1, ablation_vpd = 4, ablation_T_scale = 4)
  A <- ablation_index(Tb, pdd, SW, VPD, sw)
  expect_equal(A[3, 1], 2 + 2)                                             # 0 degC: 1 x 200/100 + 4 x 0.5
  expect_equal(A[4, 1], 5 + 4)
  expect_equal(A[2, 1], exp(-1) * 4, tolerance = 1e-12)                    # -4 degC: faded by exp(-1)
  expect_lt(A[1, 1], 0.03)                                                 # polar winter: almost nothing
  expect_equal(ablation_index(Tb, pdd, SW, NULL, sw)[3, 1], 2)             # no dewpoint: sunshine only
})

test_that("choose_ablation keeps degree days alone where they explain the snow", {
  op <- options(kinos.verbose = FALSE); on.exit(options(op))
  f <- fake_site(); ls <- f$ls
  ls <- suppressMessages(suppressWarnings(sample_pixels(ls)))
  ls <- suppressMessages(suppressWarnings(prepare_observations(ls)))
  w <- read_weather(ls); d <- landscape_series(w)
  sw <- utils::modifyList(kinos_defaults()$weather, list(ablation_sw_grid = c(0, 1, 4), ablation_pixels = 60))
  sel <- suppressMessages(choose_ablation(ls, d, ls$detected$info, sum(w$cells$elev * w$cells$weight), sw))
  expect_equal(nrow(sel$table), 3)
  expect_true(all(is.finite(sel$table$brier)))
  expect_equal(sel$a, 0)               # the synthetic snow melts by degree days only
})

test_that("update_settings brings an old landscape's weather settings to the defaults", {
  op <- options(kinos.verbose = FALSE); on.exit(options(op))
  f <- fake_site(); ls <- f$ls
  old <- ls$settings$weather
  old$ablation_sw_grid <- NULL; old$humidity <- FALSE; old$source <- "test"
  ls$settings$weather <- old
  ls <- suppressMessages(update_settings(ls, "weather", keep = "source"))
  expect_equal(ls$settings$weather$ablation_sw_grid, kinos_defaults()$weather$ablation_sw_grid)
  expect_equal(ls$settings$weather$humidity, "auto")
  expect_equal(ls$settings$weather$source, "test")
  expect_equal(load_landscape(ls$dir)$settings$weather$humidity, "auto")
  expect_error(update_settings(ls, "nonsense"))
})
