test_that("Theil-Sen slopes match the pairwise median, with interval and Mann-Kendall z", {
  set.seed(1)
  t <- 1990:2025
  Y <- matrix(rnorm(length(t) * 50, 0, 5), length(t)) + outer(t - 2000, seq(-1, 1, length.out = 50))
  Y[sample(length(Y), 100)] <- NA
  s <- sen_trend(Y, t)
  for (j in c(1, 25, 50)) {
    y <- Y[, j]; ok <- !is.na(y); tt <- t[ok]; yy <- y[ok]
    ij <- which(upper.tri(diag(length(tt))), arr.ind = TRUE)
    expect_equal(s$slope[j], stats::median((yy[ij[, 2]] - yy[ij[, 1]]) / (tt[ij[, 2]] - tt[ij[, 1]])))
  }
  expect_true(all(s$lo <= s$slope & s$slope <= s$hi))
  expect_lt(s$mk_z[1], -2); expect_gt(s$mk_z[50], 2)
  # one wild year barely moves it, the least-squares trend more
  y <- 0.5 * (t - 2000) + rnorm(length(t), 0, 1); y2 <- y; y2[length(t)] <- y2[length(t)] - 60
  d_sen <- abs(sen_trend(cbind(y2), t)$slope - sen_trend(cbind(y), t)$slope)
  d_ols <- abs(ols_trend(cbind(y2), t)$slope - ols_trend(cbind(y), t)$slope)
  expect_lt(d_sen, d_ols / 5)
  expect_true(is.na(sen_trend(cbind(c(1, 2, NA, NA, NA, NA, NA, NA, NA, NA)), 1:10)$slope))
})

test_that("snow continuity: continuous, intermittent and snowless pixel-years", {
  P <- matrix(0, 4, 366); P[, 366] <- NA
  P[1, 60:240] <- 1                                   # one continuous season
  P[2, 60:240] <- 1; P[2, c(100:110, 150:160)] <- 0     # two thaws of 11 days
  P[3, 70:72] <- 1                                    # only a short snowfall: no lasting season
  P[4, 60:240] <- 1; P[4, 20:24] <- 1                 # an early snowfall that melts (outside the season)
  m <- continuity_year(P, min_run = 10, thaw_days = 3)
  m <- as.data.frame(m)
  expect_equal(m$cont[1], 1); expect_equal(m$thaws[1], 0)
  expect_equal(m$thaws[2], 2); expect_equal(m$thaw_days[2], 22)
  expect_lt(m$cont[2], 0.9)
  expect_equal(m$no_season[3], 1); expect_true(is.na(m$cont[3]))
  expect_gt(m$out_share[4], 0)
  cs <- list(thaw_days = 3, continuous = 0.9, intermittent = 0.7, max_thaws = 1, outside = 0.2)
  expect_equal(as.character(continuity_class(c(0.97, 0.85, 0.5, 0.97), c(0.1, 2, 3, 0.1), c(0.02, 0.1, 0.3, 0.02),
                                             c(0, 0, 0, 0.6), cs)), c("continuous", "intermittent", "ephemeral", "ephemeral"))
})

test_that("trend standard errors allow for runs of good and bad years", {
  set.seed(5); t <- 1984:2026
  ar <- function(rho) as.numeric(stats::filter(stats::rnorm(length(t)), rho, method = "recursive"))
  Y0 <- replicate(400, ar(0)); Y1 <- replicate(400, ar(0.5))
  f0 <- ols_trend(Y0, t); f1 <- ols_trend(Y1, t)
  expect_lt(f0$ac[1], 0.1)
  expect_gt(f1$ac[1], 0.35); expect_lt(f1$ac[1], 0.65)       # bias of residual autocorrelation undone
  expect_equal(length(unique(f1$ac)), 1)                      # one value for the pixels of a landscape
  expect_gt(mean(abs(f1$slope / f1$se) < 1.96), 0.92)         # the true slope is 0
  expect_lt(mean(abs(f1$slope / ols_trend(Y1, t, max_rho = 0)$se) < 1.96), 0.85)   # without the allowance
  one <- ols_trend(Y1[, 1, drop = FALSE], t)                  # a single series: its own value, never negative
  expect_true(one$ac >= 0 && one$ac <= 0.7)
  s0 <- sen_trend(Y1[, 1:5], t); s1 <- sen_trend(Y1[, 1:5], t, ac = 0.5)
  expect_true(all(abs(s1$mk_z) <= abs(s0$mk_z))); expect_true(all(s1$hi - s1$lo >= s0$hi - s0$lo))
  expect_equal(s1$slope, s0$slope)
})
