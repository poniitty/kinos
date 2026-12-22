test_that("dewpoint and vapour pressure deficit come through from hourly data", {
  h <- fake_hourly()
  hr <- as.integer(format(h$time, "%H", tz = "UTC"))
  h$t2m <- 273.15 + ifelse(hr < 12, 0, 10)            # 0 degC half the day, 10 degC the other half
  h$d2m <- 273.15 - 2
  d <- hourly_to_daily(h, lon = 0)
  expect_true(all(c("Td", "VPD") %in% names(d)))
  expect_equal(d$Td[2], -2, tolerance = 1e-6)
  # daily mean of hourly deficits, larger than the deficit of the daily means
  expect_equal(d$VPD[2], mean(c(vpd(0, -2), vpd(10, -2))), tolerance = 1e-3)
  expect_gt(d$VPD[2], vpd(5, -2))
  expect_equal(sat_vp(0), 0.6108, tolerance = 1e-6)
  expect_equal(vpd(5, 8), 0)                           # a dewpoint above the air temperature is cut
  # no dewpoint: columns NA, rows kept
  d0 <- hourly_to_daily(fake_hourly(), lon = 0)
  expect_true(nrow(d0) > 0 && all(is.na(d0$Td)))
})

test_that("humidity features and the wet-bulb phase split", {
  d <- data.frame(date = seq(as.Date("2020-01-01"), by = "day", length.out = 400),
                  T = rep(c(-5, 2, 8), length.out = 400), P = 2, SW = 100, Td = rep(c(-8, -2, 4), length.out = 400))
  sw <- kinos_defaults()$weather
  W0 <- make_weather(d, c(500, 700), 600, 69, utils::modifyList(sw, list(humidity = FALSE)))
  expect_false("Td_d1" %in% names(W0$band))
  W1 <- make_weather(d, c(500, 700), 600, 69, utils::modifyList(sw, list(humidity = TRUE)))
  expect_true(all(c("Td_d1", "dpdd_m5", "dpdd_m20", "vpd_d1", "vpd_m5", "vpd_m20") %in% names(W1$band)))
  # "auto" (the default): with the dewpoint as TRUE, without it no humidity features and no error
  expect_identical(names(make_weather(d, c(500, 700), 600, 69, sw)$band), names(W1$band))
  Wa <- make_weather(d[, c("date", "T", "P", "SW")], c(500, 700), 600, 69, sw)
  expect_false("Td_d1" %in% names(Wa$band))
  expect_true(all(c("sw_m5", "sw_m20") %in% names(Wa$common)))
  expect_true(all(W1$band$Td_d1 <= W1$raw$T + 1e-9))
  Ww <- make_weather(d, c(500, 700), 600, 69, utils::modifyList(sw, list(phase = "wetbulb")))
  # with dry air (dewpoint below the air temperature) more of the precipitation falls as snow
  expect_gt(sum(Ww$raw$snowf), sum(W0$raw$snowf))
  expect_error(make_weather(d[, c("date", "T", "P", "SW")], c(500, 700), 600, 69, utils::modifyList(sw, list(humidity = TRUE))),
               "no dewpoint")
})
