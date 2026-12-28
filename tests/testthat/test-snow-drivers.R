test_that("bands of partial effects allow for neighbouring pixels that are alike", {
  skip_if_not_installed("mgcv")
  # a predictor and residuals that vary in patches of 500 m; blocks of 1 km
  set.seed(3)
  n <- 60; g <- expand.grid(i = seq_len(n), j = seq_len(n))
  patch <- function() stats::rnorm((n / 5)^2)[(ceiling(g$i / 5) - 1) * (n / 5) + ceiling(g$j / 5)]
  D <- data.frame(x1 = patch() + stats::rnorm(n^2, 0, 0.1), east = g$i / 10, north = g$j / 10, w = 1,
                  block = paste(ceiling(g$i / 10), ceiling(g$j / 10)))
  D$y <- 0.2 * D$x1 + patch() + stats::rnorm(n^2, 0, 0.3)
  m <- mgcv::bam(y ~ s(x1, k = 6), data = D, weights = w, method = "fREML", discrete = TRUE)
  bv <- block_vcov(m, D$w, D$block)
  expect_equal(bv$n_blocks, 36)
  a <- response_shapes(m, D, "x1"); b <- response_shapes(m, D, "x1", bv)
  expect_equal(a$effect, b$effect)
  expect_gt(mean(b$hi - b$lo), 2 * mean(a$hi - a$lo))
  # against refits without each block (smoothing parameters held): the same covariance
  sp <- m$sp; cf <- t(vapply(unique(D$block), function(k) {
    mm <- mgcv::gam(y ~ s(x1, k = 6), data = D[D$block != k, ], sp = sp, knots = NULL); stats::predict(mm, data.frame(x1 = 1)) - stats::predict(mm, data.frame(x1 = -1)) }, 0))
  jk <- sqrt(sum((cf - mean(cf))^2) * 35 / 36)
  X <- stats::predict(m, data.frame(x1 = 1), type = "lpmatrix") - stats::predict(m, data.frame(x1 = -1), type = "lpmatrix")
  expect_equal(sqrt(drop(X %*% bv$V %*% t(X))), jk, tolerance = 0.25)
  expect_null(block_vcov(m, D$w, rep(1:3, length.out = n^2)))      # too few blocks
  mg <- marginal_shapes(D, "x1")
  expect_true(all(mg$hi > mg$lo))
})
