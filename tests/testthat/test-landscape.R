test_that("a landscape is created from snowman outputs and reopened", {
  base <- fake_snowman()
  out <- tempfile("kinos_")
  ls <- kinos_landscape("testsite", base, out, settings = kinos_settings(n_random = 50))
  expect_s3_class(ls, "kinos_landscape")
  expect_equal(ls$sensor, "landsat")
  expect_true(file.exists(file.path(out, "testsite", "kinos.rds")))
  expect_equal(as.numeric(sf::st_area(ls$aoi)), 600 * 600)
  expect_output(print(ls), "testsite")
  ls2 <- kinos_landscape("testsite", out_dir = out)           # reopened, settings kept
  expect_equal(ls2$settings$pixels$n_random, 50)
  ls3 <- load_landscape(file.path(out, "testsite"))
  expect_equal(ls3$site_name, "testsite")
  expect_error(kinos_landscape("other", base, out), "No snowman site folder")
})

test_that("missing snowman outputs give clear errors", {
  base <- fake_snowman()
  unlink(file.path(base, "testsite", "snow_vars.tif"))
  expect_error(kinos_landscape("testsite", base, tempfile()), "snow variables")
})
