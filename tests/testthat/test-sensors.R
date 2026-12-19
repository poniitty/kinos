test_that("sensor groups", {
  f <- c("LT05_L2SP_x.tif", "LE07_L2SP_x.tif", "LC08_L2SP_x.tif", "LC09_L2SP_x.tif", "LT04_x.tif")
  expect_equal(sensor_group(f), c("TM", "ETM", "OLI", "OLI2", "TM"))
})

test_that("scene-level comparison recovers an injected sensor effect and finds none in a random split", {
  set.seed(5)
  n_sc <- 120; per <- 60
  d <- data.frame(scene = rep(seq_len(n_sc), each = per), hyear = rep(rep(2013:2018, each = n_sc / 6), each = per))
  d$exz <- rnorm(nrow(d)); d$p <- runif(nrow(d), 0.15, 0.85); d$w <- 1
  fake <- d$scene %% 2 == 0
  ua <- rnorm(n_sc, 0, 0.3)[d$scene]
  d$y <- rbinom(nrow(d), 1, plogis(qlogis(d$p) + ua + fake * (0.5 - 0.4 * d$exz)))
  d$grp <- ifelse(fake, "ETM", "OLI")
  S <- scene_effects(d, 30)
  r <- compare_scenes(S, "ETM", "OLI", c(2013, 2018), 8)
  expect_lt(abs(r$level_raw - 0.5), 3 * r$level_se)
  expect_lt(abs(r$edge_raw + 0.4), 3 * r$edge_se)
  # no effect: the same data without the injection
  d$y <- rbinom(nrow(d), 1, plogis(qlogis(d$p) + ua))
  r0 <- compare_scenes(scene_effects(d, 30), "ETM", "OLI", c(2013, 2018), 8)
  expect_lt(abs(r0$edge_raw / r0$edge_se), 3)
})
