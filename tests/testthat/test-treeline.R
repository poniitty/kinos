fake_treeline_site <- function(forest = TRUE, base = tempfile("tl_"), patchy = FALSE, seed = 3) {
  set.seed(seed)
  d <- file.path(base, "tl"); dir.create(d, recursive = TRUE)
  n <- 160
  r <- terra::rast(nrows = n, ncols = n, xmin = 500000, xmax = 500000 + 30 * n, ymin = 7650000, ymax = 7650000 + 30 * n,
                   crs = "EPSG:32634")
  xy <- terra::xyFromCell(r, seq_len(terra::ncell(r)))
  u <- (xy[, 1] - 500000) / (30 * n); v <- (xy[, 2] - 7650000) / (30 * n)
  # a ridge in the middle, running north-south: east- and west-facing slopes, plus a north-south tilt
  elev <- 300 + 700 * (1 - abs(u - 0.5) * 2) + 200 * v + 15 * sin(xy[, 1] / 90) * sin(xy[, 2] / 90)
  er <- terra::setValues(r, elev)
  ter <- terra::terrain(terra::focal(er, w = 11, fun = "mean", na.rm = TRUE), v = c("slope", "aspect"), unit = "radians")
  east <- terra::values(sin(ter$aspect) * sin(ter$slope), mat = FALSE); east[is.na(east)] <- 0
  # true line 700 m, 60 m higher on west-facing (afternoon sun) slopes per 0.25 of westness
  ztl <- 700 - 240 * east
  pf <- 0.7 * stats::plogis((ztl - elev) / 25)
  lc <- if (forest) ifelse(stats::runif(length(elev)) < pf, 1, 3) else rep(3, length(elev))
  if (patchy) {
    # plantations: square stands of ~360 m scattered over the lower land (more of them lower down),
    # each planted up to its own elevation; moorland around them; no forest-tundra transition
    rr <- (seq_len(n * n) - 1) %/% n; cc <- (seq_len(n * n) - 1) %% n
    blk <- paste(rr %/% 12, cc %/% 12)
    ub <- unique(blk)
    zb <- tapply(elev, blk, mean)[ub]
    plant <- ub[stats::runif(length(ub)) < 0.35 * stats::plogis((900 - zb) / 100)]
    top <- stats::setNames(stats::runif(length(ub), 450, 950), ub)
    lc <- ifelse(blk %in% plant & elev < top[blk] & stats::runif(length(elev)) < 0.9, 1, 3)
  }
  sv <- c(terra::setValues(r, 150 + elev / 20 + stats::rnorm(length(elev), 0, 5)), er, terra::setValues(r, lc)); names(sv) <- c("scd", "elevation", "esalc")
  terra::writeRaster(sv, file.path(d, "snow_variables.tif"))
  dir.create(file.path(d, "classifications")); dir.create(file.path(d, "imagery"))
  cl <- rep(terra::setValues(r, 1), 6); names(cl) <- c("class", "land", "water", "snow", "cloud", "artif")
  f1 <- "LC08_L2SP_196013_20200701_20200708_02_T1_100000GMT.tif"
  terra::writeRaster(cl, file.path(d, "classifications", f1), datatype = "INT1U")
  utils::write.csv(data.frame(file = f1, date = "2020-07-01"), file.path(d, "imagery", "lss_final.csv"), row.names = FALSE)
  ls <- kinos_landscape("tl", snowman_dir = base, settings = kinos_settings(n_random = 200, thin_step = 2))
  list(ls = ls, elev = elev, east = east, ztl = ztl)
}

test_that("the treeline is found where forest gives way with elevation, aspect-dependent", {
  f <- fake_treeline_site()
  tl <- suppressMessages(find_treeline(f$ls, margin_m = 0))
  expect_true(tl$detected)
  p <- tl$params
  expect_equal(p$z_flat, 700, tolerance = 40)                 # the true line on flat ground
  expect_lt(p$z_east, p$z_west)                               # higher on west-facing slopes, as simulated
  expect_true(file.exists(file.path(f$ls$dir, "results", "tundra.gpkg")))
  pol <- sf::st_read(file.path(f$ls$dir, "results", "tundra.gpkg"), quiet = TRUE)
  expect_gt(sum(pol$area_km2), 1)
  # the margin lowers the line: more tundra
  tl2 <- suppressMessages(find_treeline(f$ls, margin_m = 50, write = FALSE))
  expect_gt(tl2$params$tundra_share, p$tundra_share)
  # the mask in the sample: no pixel well below the line
  ls <- f$ls; ls$settings$pixels$forest_mask <- "treeline"
  ls <- suppressMessages(sample_pixels(ls))
  px <- read_pixels(ls)
  zt <- f$ztl[px$cell]
  expect_lt(mean(px$elev < zt - 100), 0.01)
})

test_that("patchy forest (plantations) is no climatic treeline", {
  for (sd in 1:3) {
    f <- fake_treeline_site(patchy = TRUE, seed = sd)
    expect_message(tl <- find_treeline(f$ls), "no climatically controlled treeline")
    expect_false(tl$detected)
    expect_equal(tl$params$status, "no climatic treeline")
    expect_false(file.exists(file.path(f$ls$dir, "results", "tundra.gpkg")))
  }
  # and the treeline mask falls back to the forest mask
  ls <- f$ls; ls$settings$pixels$forest_mask <- "treeline"
  expect_message(ls <- sample_pixels(ls), "forest is masked instead")
  expect_equal(ls$detected$info$forest_mask, "forest")
})

test_that("no forest, no treeline: nothing masked", {
  f <- fake_treeline_site(forest = FALSE)
  tl <- suppressMessages(find_treeline(f$ls))
  expect_false(tl$detected)
  expect_match(tl$params$reason, "lowland forest share")
  expect_equal(tl$params$status, "no forest")
  ls <- f$ls; ls$settings$pixels$forest_mask <- "treeline"
  ls <- suppressMessages(sample_pixels(ls))
  expect_equal(nrow(read_pixels(ls)), 200)
})

test_that("forest and water masks: forest, treeline, none; water on or off", {
  f <- fake_treeline_site()
  r <- terra::rast(f$ls$snow_vars); lc <- terra::values(r$esalc, mat = FALSE)
  # forest (default): no forest pixel sampled
  ls <- suppressMessages(sample_pixels(f$ls)); px <- read_pixels(ls)
  expect_equal(ls$detected$info$forest_mask, "forest")
  expect_false(any(lc[px$cell] == 1))
  # treeline: forest above the line may be sampled, nothing well below it
  ls <- f$ls; ls$settings$pixels$forest_mask <- "treeline"
  ls <- suppressMessages(sample_pixels(ls)); px <- read_pixels(ls)
  expect_equal(ls$detected$info$forest_mask, "treeline")
  expect_lt(mean(px$elev < f$ztl[px$cell] - 100), 0.01)
  # none: a warning, forest pixels sampled
  ls <- f$ls; ls$settings$pixels$forest_mask <- "none"
  expect_warning(ls <- suppressMessages(sample_pixels(ls)), "not reliable under a canopy")
  expect_true(any(lc[read_pixels(ls)$cell] == 1))
  # treeline without a treeline: back to the forest mask
  g <- fake_treeline_site(forest = FALSE)
  ls <- g$ls; ls$settings$pixels$forest_mask <- "treeline"
  expect_message(ls <- sample_pixels(ls), "forest is masked instead")
  expect_equal(ls$detected$info$forest_mask, "forest")
  # water off: a warning
  ls <- f$ls; ls$settings$pixels$water_mask <- FALSE
  expect_warning(suppressMessages(sample_pixels(ls)), "ice dynamics")
  expect_error(kinos_settings(forest_mask = "trees") |> (function(s) forest_mask_of(list(settings = s)))(), "should be one of")
})
