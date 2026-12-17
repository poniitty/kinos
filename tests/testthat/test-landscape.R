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

test_that("by default the outputs go into the snowman site folder", {
  base <- fake_snowman()
  ls <- kinos_landscape("testsite", base)
  expect_true(file.exists(file.path(base, "testsite", "kinos", "kinos.rds")))
  ls2 <- kinos_landscape("testsite", base, out_dir = base)          # the same folder
  expect_equal(ls2$dir, ls$dir)
  expect_equal(load_landscape(file.path(base, "testsite", "kinos"))$site_name, "testsite")
})

test_that("missing snowman outputs give clear errors", {
  base <- fake_snowman()
  unlink(file.path(base, "testsite", "snow_variables.tif"))
  expect_error(kinos_landscape("testsite", base, tempfile()), "snow_variables.tif")
})
