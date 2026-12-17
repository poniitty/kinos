# A snowman site with images and classifications: a smooth landscape pattern seen by Tier 1 scenes,
# one Tier 2 scene of another place, one Tier 2 scene in place and one Tier 1 scene one pixel off
fake_geo_site <- function() {
  set.seed(42)
  base <- tempfile("geo_"); d <- file.path(base, "site")
  for (s in c("imagery", "classifications")) dir.create(file.path(d, s), recursive = TRUE)
  n <- 80
  r <- terra::rast(nrows = n, ncols = n, xmin = 0, xmax = n * 30, ymin = 0, ymax = n * 30, crs = "EPSG:32634")
  smooth <- function(seed) { set.seed(seed); x <- terra::setValues(r, rnorm(n * n))
    x <- terra::focal(x, matrix(1, 7, 7), mean, na.rm = TRUE); x <- (x - terra::global(x, "mean")[[1]]) / terra::global(x, "sd")[[1]]; x }
  field <- smooth(1); other <- smooth(2)
  shift1 <- function(x) { m <- terra::as.matrix(x, wide = TRUE); m <- cbind(m[, 1], m[, -n]); terra::setValues(x, as.vector(t(m))) }
  dn <- function(refl) round((refl + 0.2) / 2.75e-5)
  write_scene <- function(file, f) {
    f <- tanh(f / 2)
    ndvi <- 0.5 + 0.2 * f
    red <- terra::setValues(r, 0.05); nir <- red * (1 + ndvi) / (1 - ndvi)
    green <- terra::setValues(r, 0.06); swir <- 0.15 + 0.03 * f
    im <- c(green, green, red, nir, swir, swir, swir); names(im) <- paste0("SR_B", 1:7)  # TM: B2 green, B3 red, B4 NIR, B5 SWIR1
    im <- c(im, red, red); names(im)[8:9] <- c("ST_B10", "QA_PIXEL")
    terra::writeRaster(dn(im + terra::setValues(r, rnorm(n * n, 0, 0.003))), file.path(d, "imagery", file), datatype = "INT2U")
    cls <- c(terra::setValues(r, 1), terra::setValues(r, 100), terra::setValues(r, 0), terra::setValues(r, 0),
             terra::setValues(r, 0), terra::setValues(r, 0))
    names(cls) <- c("class", "land", "water", "snow", "cloud", "artif")
    terra::writeRaster(cls, file.path(d, "classifications", file), datatype = "INT1U")
  }
  rows <- list()
  for (y in 2000:2011) for (doy in c(180, 190, 200)) {
    date <- as.Date(doy - 1, origin = sprintf("%d-01-01", y))
    rows[[length(rows) + 1]] <- data.frame(date = date, year = y, doy = doy, tier = "T1", kind = "good")
  }
  sc <- do.call(rbind, rows)
  at <- function(y) which(sc$year == y & sc$doy == 190)
  sc$kind[at(2003)] <- "elsewhere"; sc$tier[at(2003)] <- "T2"
  sc$kind[at(2004)] <- "t2good";    sc$tier[at(2004)] <- "T2"
  sc$kind[at(2005)] <- "shifted"
  sc$file <- sprintf("LT05_L2SP_194012_%s_20220506_02_%s_093131GMT.tif", format(sc$date, "%Y%m%d"), sc$tier)
  sc$satid <- "LT05"
  for (k in seq_len(nrow(sc))) {
    f <- switch(sc$kind[k], elsewhere = other, shifted = shift1(field), field)
    write_scene(sc$file[k], f)
  }
  utils::write.csv(sc[, c("file", "date", "tier", "satid")], file.path(d, "imagery", "lss_final.csv"), row.names = FALSE)
  sv <- c(terra::setValues(r, 150), terra::setValues(r, 600), terra::setValues(r, 3)); names(sv) <- c("scd", "elevation", "esalc")
  terra::writeRaster(sv, file.path(d, "snow_variables.tif"))
  list(base = base, sc = sc)
}

test_that("the geolocation check fails a scene of another place and finds a one-pixel shift", {
  op <- options(kinos.verbose = FALSE); on.exit(options(op))
  s <- fake_geo_site()
  ls <- kinos_landscape("site", s$base)
  ls <- check_geolocation(ls, min_px = 300, workers = 1)
  g <- read_geolocation(ls)
  k <- match(s$sc$file, g$file)
  expect_false(g$ok[k[s$sc$kind == "elsewhere"]])
  expect_true(g$ok[k[s$sc$kind == "t2good"]])
  expect_true(all(g$ok[k[s$sc$kind == "good"]]))
  sh <- g[k[s$sc$kind == "shifted"], ]
  expect_true(sh$ok)
  expect_equal(c(sh$shift_x, sh$shift_y), c(1, 0))     # content one column east of where it belongs
  expect_true(all(g$shift_x[k[s$sc$kind == "good"]] == 0))
  expect_true("geolocation" %in% names(ls$steps))
})

test_that("the geolocation check needs the images", {
  op <- options(kinos.verbose = FALSE); on.exit(options(op))
  s <- fake_geo_site()
  unlink(file.path(s$base, "site", "imagery", s$sc$file[1]))
  ls <- kinos_landscape("site", s$base)
  expect_error(check_geolocation(ls, workers = 1), "needs the raw images")
})
