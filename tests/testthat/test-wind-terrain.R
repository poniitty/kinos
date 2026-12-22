test_that("hourly wind becomes daily mean wind, speed and drift potential", {
  tm <- as.POSIXct("2020-01-01 00:00", tz = "UTC") + 3600 * (0:71)
  h <- data.frame(time = tm, u10 = rep(c(10, 0), each = 36), v10 = 0)
  d <- hourly_wind_daily(h, lon = 0)
  expect_equal(nrow(d), 3)
  expect_equal(d$WS[1], 10); expect_equal(d$DU[1], 125)                    # (10 - 5)^3 along the wind
  expect_equal(d$DU[3], 0); expect_equal(d$WS[3], 0)
  expect_equal(from_dir(1, 0), 270)                                         # blowing east: from the west
  expect_equal(from_dir(0, -1), 0)
  expect_equal(ang_diff(10, 350), 20); expect_equal(ang_diff(350, 10), -20)
  expect_equal(length(date_runs(as.Date("2020-01-01") + c(0, 1, 2, 5, 6))), 2)
})

test_that("wind shelter and sky view follow the terrain", {
  Z <- matrix(0, 41, 41); Z[, 21:23] <- 30          # a north-south wall 30 m high in columns 21-23
  # west of the wall, looking east (wind from the east): sheltered by 30 m at 60 m -> atan(30 / 60)
  a <- ray_max_angle(Z, 20, 19, 90, 300, 30)$angle
  expect_equal(a, atan(30 / 60) * 180 / pi, tolerance = 1e-8)
  expect_lt(ray_max_angle(Z, 20, 19, 270, 300, 30)$angle, 0.001)          # open to the west
  e <- ray_max_angle(Z, 20, 3, 270, 300, 30)
  expect_true(e$edge)
  # valley bottom between two walls sees less sky than flat ground far away
  Z2 <- matrix(0, 61, 61); Z2[, c(25:26, 36:37)] <- 100
  sv <- function(r, c) 1 - mean(vapply(seq(0, 337.5, 22.5), function(az) {
    x <- ray_max_angle(Z2, r, c, az, 600, 30)$angle; sin(pmax(x, 0) * pi / 180) }, 0))
  expect_lt(sv(30, 31), sv(30, 5))
})

test_that("screen_predictors leaves out a copy of an earlier predictor", {
  set.seed(4); n <- 500
  D <- data.frame(a = rnorm(n), b = rnorm(n)); D$c <- D$a^2 + rnorm(n, 0, 0.01)
  s <- screen_predictors(D, c("a", "b", "c"))
  expect_equal(s$kept, c(TRUE, TRUE, FALSE))
  expect_match(s$reason[3], "described by a")
})
