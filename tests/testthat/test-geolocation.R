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
  shiftk <- function(x, k) { m <- terra::as.matrix(x, wide = TRUE); m <- cbind(m[, rep(1, k)], m[, 1:(n - k)]); terra::setValues(x, as.vector(t(m))) }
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
  sc$kind[at(2006)] <- "shifted3"; sc$tier[at(2006)] <- "T2"
  sc$kind[at(2007)] <- "t2noisy";  sc$tier[at(2007)] <- "T2"
  sc$kind[at(2008)] <- "shifted6"
  sc$file <- sprintf("LT05_L2SP_194012_%s_20220506_02_%s_093131GMT.tif", format(sc$date, "%Y%m%d"), sc$tier)
  sc$satid <- "LT05"
  for (k in seq_len(nrow(sc))) {
    f <- switch(sc$kind[k], elsewhere = other, shifted = shiftk(field, 1), shifted3 = shiftk(field, 3), shifted6 = shiftk(field, 6),
                t2noisy = field + terra::setValues(r, rnorm(n * n, 0, 1.2)), field)
    write_scene(sc$file[k], f)
  }
  utils::write.csv(sc[, c("file", "date", "tier", "satid")], file.path(d, "imagery", "lss_final.csv"), row.names = FALSE)
  sv <- c(terra::setValues(r, 150), terra::setValues(r, 600), terra::setValues(r, 3)); names(sv) <- c("scd", "elevation", "esalc")
  terra::writeRaster(sv, file.path(d, "snow_variables.tif"))
  list(base = base, sc = sc)
}

test_that("the geolocation check fails a scene of another place, keeps noisy ones and registers shifts", {
  op <- options(kinos.verbose = FALSE); on.exit(options(op))
  s <- fake_geo_site()
  ls <- kinos_landscape("site", s$base)
  ls <- check_geolocation(ls, min_px = 300, max_search_px = 9, workers = 1)
  g <- read_geolocation(ls)
  k <- match(s$sc$file, g$file)
  expect_false(g$ok[k[s$sc$kind == "elsewhere"]])
  expect_true(g$ok[k[s$sc$kind == "t2good"]])
  expect_true(all(g$ok[k[s$sc$kind == "good"]]))
  sh <- g[k[s$sc$kind == "shifted"], ]
  expect_true(sh$ok)
  expect_equal(c(sh$shift_x, sh$shift_y), c(1, 0))     # content one column east of where it belongs
  expect_true(all(g$shift_x[k[s$sc$kind == "good"]] == 0))
  s3 <- g[k[s$sc$kind == "shifted3"], ]
  expect_true(s3$ok)
  expect_equal(c(s3$shift_x, s3$shift_y), c(3, 0))
  expect_true(g$ok[k[s$sc$kind == "t2noisy"]])
  s6 <- g[k[s$sc$kind == "shifted6"], ]
  expect_true(s6$ok)
  expect_equal(c(s6$shift_x, s6$shift_y), c(6, 0))
  expect_lt(g$r0[k[s$sc$kind == "elsewhere"]], 0.3)
  expect_true("geolocation" %in% names(ls$steps))
  # a second call keeps the finished check (also once the images are gone); redo checks again
  t0 <- file.mtime(file.path(ls$dir, "geolocation.csv"))
  unlink(file.path(s$base, "site", "imagery", s$sc$file[1]))
  ls2 <- kinos_landscape("site", s$base)
  expect_silent(ls2 <- check_geolocation(ls2, workers = 1))
  expect_equal(file.mtime(file.path(ls$dir, "geolocation.csv")), t0)
  expect_error(check_geolocation(ls2, workers = 1, redo = TRUE), "needs the raw images")
})

test_that("the geolocation check needs the images", {
  op <- options(kinos.verbose = FALSE); on.exit(options(op))
  s <- fake_geo_site()
  unlink(file.path(s$base, "site", "imagery", s$sc$file[1]))
  ls <- kinos_landscape("site", s$base)
  expect_error(check_geolocation(ls, workers = 1), "needs the raw images")
})

# snowman's scene table after snowman::locate_landsat() 0.3.0
snowman_checked <- function(s, status = "in place", dx = 0, terrain = NA, version = 2) {
  f <- file.path(s$base, "site", "imagery", "lss_final.csv")
  x <- utils::read.csv(f)
  x$geo_status <- status; x$geo_dx <- dx; x$geo_dy <- 0; x$geo_x <- 0.1; x$geo_y <- 0; x$geo_z <- 20
  x$geo_terrain <- terrain; x$geo_version <- version
  utils::write.csv(x, f, row.names = FALSE)
  x
}

test_that("snowman's geolocation check is taken over, without images", {
  op <- options(kinos.verbose = FALSE); on.exit(options(op))
  s <- fake_geo_site()
  st <- rep(c("in place", "relocated", "unverified", "not checked"), length.out = nrow(s$sc))
  snowman_checked(s, status = st, dx = ifelse(st == "relocated", 12, 0))
  unlink(list.files(file.path(s$base, "site", "imagery"), "tif$", full.names = TRUE))
  ls <- kinos_landscape("site", s$base)
  ls <- check_geolocation(ls, workers = 1)
  g <- read_geolocation(ls)
  expect_equal(nrow(g), nrow(s$sc))
  expect_true(all(g$ok)); expect_true(all(g$shift_x == 0 & g$shift_y == 0)); expect_true(all(g$evidence == "snowman"))
  expect_equal(g$geo_dx[match(s$sc$file, g$file)], ifelse(st == "relocated", 12, 0))
  expect_equal(ls$steps$geolocation$source, "snowman")
  # a second call changes nothing (the file keeps its time, so run_kinos() has nothing to redo)
  f <- file.path(ls$dir, "geolocation.csv"); Sys.setFileTime(f, Sys.time() - 1000); t0 <- file.mtime(f)
  expect_silent(ls <- check_geolocation(load_landscape(ls$dir)))
  expect_equal(file.mtime(f), t0)
  # a new scene that snowman has not checked yet
  tab <- file.path(s$base, "site", "imagery", "lss_final.csv"); x <- utils::read.csv(tab)
  x$geo_version[3] <- NA; x$geo_status[3] <- NA; utils::write.csv(x, tab, row.names = FALSE)
  expect_warning(ls <- check_geolocation(ls), "1 scene\\(s\\) have been added")
  g <- read_geolocation(ls); expect_equal(sum(g$reason == "not checked yet"), 1); expect_true(all(g$ok))
  # the imagery is not needed any more
  expect_error(clean_kinos(kinos_landscape("site", s$base), "imagery"), NA)
})

test_that("snowman's check replaces an earlier one of kinos, unless the images are asked for", {
  op <- options(kinos.verbose = FALSE); on.exit(options(op))
  s <- fake_geo_site()
  ls <- kinos_landscape("site", s$base)
  ls <- check_geolocation(ls, min_px = 300, max_search_px = 9, workers = 1)
  g0 <- read_geolocation(ls)
  expect_gt(sum(!g0$ok | g0$shift_x != 0), 2); expect_equal(ls$steps$geolocation$source, "kinos")
  # kinos has read its observations with that check
  sc <- data.frame(file = g0$file, keep = g0$ok, geo_ok = g0$ok, shift_x = g0$shift_x, shift_y = g0$shift_y)
  saveRDS(sc, file.path(ls$dir, "scenes.rds"))
  expect_false(places_changed(ls))
  snowman_checked(s)
  expect_true(places_changed(ls))                             # left-out and shifted scenes are in place now
  ls2 <- check_geolocation(ls)
  expect_equal(ls2$steps$geolocation$source, "snowman")
  expect_true(all(read_geolocation(ls2)$shift_x == 0))
  # read again: no change until snowman corrects a scene, sets one aside, or the like
  sc$keep <- sc$geo_ok <- TRUE; sc$shift_x <- sc$shift_y <- 0L
  saveRDS(sc, file.path(ls$dir, "scenes.rds"))
  Sys.setFileTime(file.path(ls$dir, "scenes.rds"), Sys.time() + 10)
  expect_false(places_changed(ls2))
  k <- 5; snowman_checked(s, dx = replace(rep(0, nrow(sc)), k, 3))
  expect_false(places_changed(ls2))                           # its classification is older than the observations
  cl <- file.path(s$base, "site", "classifications", s$sc$file[k])
  Sys.setFileTime(cl, Sys.time() + 1000)
  expect_true(places_changed(ls2))
  Sys.setFileTime(cl, Sys.time() - 1000)
  x <- snowman_checked(s); utils::write.csv(x[-7, ], file.path(s$base, "site", "imagery", "lss_final.csv"), row.names = FALSE)
  expect_true(places_changed(ls2))                            # a scene in use has been set aside
  # kinos' own check, asked for, stays
  ls3 <- check_geolocation(ls2, min_px = 300, max_search_px = 9, workers = 1, source = "images", redo = TRUE)
  expect_equal(ls3$steps$geolocation$source, "images")
  expect_gt(sum(read_geolocation(ls3)$shift_x != 0), 2)
  expect_equal(check_geolocation(ls3, workers = 1)$steps$geolocation$source, "images")
  expect_false(places_changed(ls3))
})
