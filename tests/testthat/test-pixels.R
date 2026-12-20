test_that("sample_pixels() takes the number of pixels as an argument, with a ceiling", {
  fs <- fake_site(years = 1995:1997)
  ls <- suppressMessages(sample_pixels(fs$ls, n = 200))
  px <- read_pixels(ls)
  expect_equal(nrow(px), 200)
  expect_equal(ls$settings$pixels$n_random, 200L)
  expect_equal(load_landscape(ls$dir)$settings$pixels$n_random, 200L)    # stored with the landscape
  ls$settings$pixels$max_random <- 120
  expect_message(ls <- sample_pixels(ls, n = 500), "capped at max_random = 120")
  expect_equal(nrow(read_pixels(ls)), 120)
  ls <- suppressMessages(sample_pixels(ls, n = 20))                   # small samples keep a small tail
  px <- read_pixels(ls)
  expect_equal(nrow(px), 20)
  expect_lte(sum(px$stratum == max(px$stratum)), 2)
  expect_error(sample_pixels(ls, n = 0), "positive")
})
