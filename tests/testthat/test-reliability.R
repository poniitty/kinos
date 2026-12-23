test_that("the image-thinning curve is made non-increasing and read for the images needed", {
  expect_equal(decreasing_fit(c(0.5, 0.4, 0.45, 0.2), c(1, 1, 1, 1)), c(0.5, 0.425, 0.425, 0.2))
  expect_equal(decreasing_fit(c(0.1, 0.1)), c(0.1, 0.1))
  expect_equal(images_needed(c(0, 1, 2, 4), c(0.2, 0.1, 0.1, 0.1), 0.3), 0)
  expect_true(is.na(images_needed(c(0, 4), c(0.6, 0.5), 0.3)))
  expect_equal(images_needed(c(0, 1, 3), c(0.6, 0.4, 0.2), 0.3), 2, tolerance = 0.3)  # between 1 and 3 on log(k + 1)
})

test_that("transition brackets come from the last snowy and first snow-free image", {
  ob <- data.frame(pix = c(1, 1, 1, 1, 2, 2), hday = c(200, 230, 240, 260, 200, 250), y = c(1, 0.95, 0, 0, 1, 1))
  b <- transition_bracket(ob, 3, 123, 366, snow_first = TRUE)
  expect_equal(b$lo, c(230, NA, NA)); expect_equal(b$hi, c(240, NA, NA))     # pixel 2 never seen bare
  o2 <- data.frame(pix = 1, hday = c(20, 40, 60), y = c(0, 0, 1))
  b2 <- transition_bracket(o2, 1, 1, 182, snow_first = FALSE)
  expect_equal(c(b2$lo, b2$hi), c(40, 60))
})

test_that("unreliable metrics are left out of the annual series and the landscape tables", {
  an <- data.frame(pix = rep(1:2, each = 4), hyear = rep(2000:2003, 2), sdd = 250, onset = 40, scd = 200,
                   source = rep(c("model (offset-adjusted)", "model (offset-adjusted)", "reconstruction", "reconstruction"), 2))
  met <- data.frame(metric = c("sdd", "onset", "scd"), model_r = c(0.9, 0.9, 0.5), eval_years = 10, model_mae = 1,
                    model_ok = c(TRUE, TRUE, FALSE), season_ok = c(TRUE, FALSE, TRUE), reason = "")
  rel <- list(metrics = met, years = data.frame(hyear = 2002:2003, n_scenes = c(20, 3), scd_ok = c(TRUE, FALSE),
                                                sdd_bracketed = 1, onset_bracketed = 1),
              season_ok = TRUE, ephemeral_pix = character(0), settings = list(drop_ephemeral_pixels = FALSE))
  a <- apply_reliability(an, "combined", rel, NULL)
  expect_true(all(a$sdd == 250))                                  # reliable: all kept, few images or none
  expect_true(all(is.na(a$onset)))                                # no lasting season: left out
  expect_equal(a$scd[!is.na(a$scd)], c(200, 200))                 # model unreliable: only the well-observed image year
  expect_true(all(a$hyear[!is.na(a$scd)] == 2002))
  expect_identical(apply_reliability(an, "combined", NULL, NULL), an)
  tab <- data.frame(series = c("model", "recon", "recon", "combined", "combined"), hyear = c(2000, 2002, 2003, 2000, 2002),
                    snow_days = 100, melt50 = 200, onset50 = 30)
  f <- filter_landscape(tab, rel, first_recon = 2002)
  expect_equal(nrow(f), 5)                                        # melt-out of the hindcast is still reliable
  expect_equal(f$snow_days, c(NA, 100, NA, NA, 100))
  tab$melt50 <- NULL
  expect_equal(nrow(filter_landscape(tab, rel, first_recon = 2002)), 3)   # hindcast rows with nothing left go
  expect_true(all(is.na(f$onset50))); expect_true(all(f$melt50 == 200))
})
