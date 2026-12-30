test_that("persistence classes follow the survival share", {
  cls <- kinos:::persistence_class(c(0, 0.05, 0.2, 0.5, 0.8, 1, NA), c(frequent = 0.2, perennial = 0.8))
  expect_equal(as.character(cls), c("seasonal", "occasional", "occasional", "frequent", "perennial", "perennial", NA))
  u <- kinos:::trend_usable(cls)
  expect_equal(u$sdd, c(TRUE, TRUE, TRUE, FALSE, FALSE, FALSE, FALSE))
  expect_equal(u$scd, c(TRUE, TRUE, TRUE, TRUE, FALSE, FALSE, FALSE))
})

test_that("survival trends have the sign of the change", {
  set.seed(1)
  yrs <- 1971:2020
  p_down <- stats::plogis(2 - 0.1 * (yrs - 1971))
  Z <- cbind(stats::rbinom(50, 1, p_down) == 1, rep(FALSE, 50), rep(TRUE, 50))
  sv <- kinos:::survival_trend(Z, yrs, 1:3)
  expect_lt(sv$ame[1], 0)
  expect_lt(sv$p[1], 0.01)
  expect_equal(sv$ame[2:3], c(0, 0))
})

test_that("melt-out trends are left out for frequently persistent snow", {
  yrs <- 1981:2020
  M <- cbind(150 - 0.5 * (yrs - 1981), ifelse(seq_along(yrs) %% 2 == 0, 367, 300))
  tr <- kinos:::censored_trend(M, yrs, max_cens = 0.2)
  expect_equal(tr$method, c("ols", "persistent"))
  expect_equal(tr$slope[1], -0.5)
})

test_that("the errors of censored melt-out trends allow for runs of years like the others", {
  skip_if_not_installed("survival")
  set.seed(8)
  yrs <- 1984:2026
  M <- 343 + 13 * replicate(30, as.numeric(stats::arima.sim(list(ar = 0.5), length(yrs), sd = sqrt(0.75))))
  o <- kinos:::ols_trend(M, yrs)
  expect_gt(o$ac[1], 0.3)
  tr <- kinos:::censored_trend(M, yrs)                         # the latest melts are censored at 367
  j <- tr$method == "censored"
  expect_gt(sum(j), 10)
  # a few censored years hardly change what the other years tell: errors of about the same size
  expect_equal(stats::median(tr$se[j] / o$se[j]), 1, tolerance = 0.15)
})
