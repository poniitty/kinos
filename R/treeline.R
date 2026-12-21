# Elevational treeline and the tundra above it ------------------------------------------------------------

#' Find the elevational treeline of a landscape
#'
#' Estimates where forest gives way to tundra with elevation, from the ESA WorldCover tree class
#' (snowman's `esalc` 1) and the elevation, and returns the tundra above it. The share of forest among
#' the land cells (water left out) is modelled as
#'
#' `forest share = m * plogis(a + b * z + c_n * northness + c_e * eastness [+ c_x * x + c_y * y])`
#'
#' fitted from the 50 m elevation band with the most forest upwards (lower lands may hold mires, fields
#' or coast with less forest), where `m` is the forest share of that band,
#' `z` the elevation, northness and eastness come from the terrain smoothed over `smooth_m` (the
#' aspect of the hillside, not of each 30 m cell) and `x`, `y` a gentle planar trend across the
#' landscape (`spatial = TRUE`). The line is drawn where the share falls to `level` of the lowland
#' share (0.5: the middle of the forest-tundra transition), lowered by `margin_m`, so that tundra is
#' rather kept than lost; forest cells left above it are excluded by the land cover anyway. It follows
#' the hillside aspect (south-facing slopes usually reach higher) and changes smoothly across the
#' landscape, not every forest patch.
#'
#' The line is used only when the transition is clear: lowland forest share at least `min_forest`, a
#' transition no wider than `max_width_m` (10-90 % of the fitted curve), at most `max_forest_above`
#' forest among the land cells beyond the transition (more than half its width above the line), and at
#' least `min_tundra_share` of the land above the line.
#' Otherwise nothing is masked (`detected = FALSE`, with the reason).
#'
#' With `kinos_settings(forest_mask = "treeline")` [sample_pixels()] runs it and samples only above the
#' line, forest above it included (and so do the maps, the snow-cover area of [landscape_snow()] and
#' the other analyses); where no line is found, the forest is masked instead.
#'
#' @param ls A landscape (snowman's `snow_variables.tif` with elevation and land cover).
#' @param write Write `results/treeline.csv` (parameters, line at the main aspects, checks),
#'   `results/tundra.gpkg` (tundra polygons) and `results/tundra.tif` (1 tundra, 0 below the line).
#' @param ... Settings that replace those of `ls$settings$pixels$treeline` for this call.
#' @return A list: `detected`, `reason`, `params` (one-row data frame), `tundra` (SpatRaster, 1/0, NA off
#'   the land) and `polygons` (sf), invisibly.
#' @export
find_treeline <- function(ls, write = TRUE, ...) {
  check_landscape(ls)
  st <- utils::modifyList(kinos_defaults()$pixels$treeline, utils::modifyList(ls$settings$pixels$treeline %||% list(), list(...)))
  sv <- terra::rast(ls$snow_vars)
  elev <- sv$elevation; lc <- sv$esalc
  inside <- terra::rasterize(terra::vect(ls$aoi), elev, touches = TRUE)
  land <- !is.na(elev) & !is.na(inside) & lc != 8 & lc != 7         # water, snow and ice left out
  # aspect of the hillside: terrain of the smoothed elevation
  r <- terra::res(elev)[1]
  k <- max(3, 2 * round(st$smooth_m / r / 2) + 1)
  es <- terra::focal(elev, w = k, fun = "mean", na.rm = TRUE)
  ter <- terra::terrain(es, v = c("slope", "aspect"), unit = "radians")
  ter <- terra::ifel(is.na(ter), 0, ter)
  north <- cos(ter$aspect) * sin(ter$slope); east <- sin(ter$aspect) * sin(ter$slope)
  V <- data.frame(z = terra::values(elev, mat = FALSE), f = terra::values(lc, mat = FALSE) == 1,
                  land = terra::values(land, mat = FALSE) %in% TRUE,
                  n = terra::values(north, mat = FALSE), e = terra::values(east, mat = FALSE))
  xy <- terra::xyFromCell(elev, seq_len(terra::ncell(elev)))
  V$x <- (xy[, 1] - mean(xy[, 1])) / 10000; V$y <- (xy[, 2] - mean(xy[, 2])) / 10000   # per 10 km
  L <- V[V$land & is.finite(V$z) & !is.na(V$f), ]
  out <- list(detected = FALSE, reason = "", params = NULL, tundra = NULL, polygons = NULL)
  fail <- function(reason, params = data.frame()) {
    out$reason <- reason
    p <- cbind(data.frame(detected = FALSE, reason = reason), params)
    if (write) utils::write.csv(p, rpath(ls, "treeline.csv"), row.names = FALSE)
    msg("%s: no clear elevational treeline (%s): no pixels masked", ls$site_name, reason)
    out$params <- p
    invisible(out)
  }
  if (nrow(L) < 1000) return(fail("too few land cells"))
  # lowland forest share: the highest share of the 50 m bands (bands of at least 1 % of the land)
  bnd <- floor(L$z / 50)
  bs <- tapply(L$f, bnd, mean); bn <- tapply(L$f, bnd, length)
  big <- bn >= max(200, 0.01 * nrow(L))
  m <- max(bs[big], 0)
  # the decline is fitted from the band of the most forest upwards: below it the lowlands can hold
  # mires, fields or coast with less forest, which would blur the transition
  z_peak <- 50 * as.numeric(names(bs)[big][which.max(bs[big])])
  if (m < st$min_forest) return(fail(sprintf("lowland forest share %.2f < %.2f", m, st$min_forest), data.frame(lowland_share = m)))
  m <- min(m, 0.999)
  # fit on a sample of the land cells
  set.seed(1)
  Lf <- L[L$z >= z_peak, ]
  S <- Lf[sample.int(nrow(Lf), min(nrow(Lf), st$max_cells)), ]
  z0 <- stats::median(S$z)
  X <- cbind(1, (S$z - z0) / 100, S$n, S$e, if (isTRUE(st$spatial)) cbind(S$x, S$y))
  nll <- function(b) {
    p <- m * stats::plogis(as.vector(X %*% b)); p <- pmin(pmax(p, 1e-9), 1 - 1e-9)
    -sum(ifelse(S$f, log(p), log(1 - p)))
  }
  b0 <- stats::coef(stats::glm.fit(X, S$f, family = stats::binomial()))
  b0[is.na(b0)] <- 0
  fit <- stats::optim(b0, nll, method = "BFGS", control = list(maxit = 500))
  b <- fit$par
  if (b[2] >= 0) return(fail("forest does not decrease with elevation", data.frame(lowland_share = m)))
  width <- 100 * 2 * stats::qlogis(0.9) / abs(b[2])                   # 10-90 % of the curve, m
  # the line, per cell
  eta <- stats::qlogis(st$level)
  ztl <- function(D) z0 + 100 * (eta - b[1] - b[3] * D$n - b[4] * D$e -
                                   (if (isTRUE(st$spatial)) b[5] * D$x + b[6] * D$y else 0)) / b[2] - st$margin_m
  L$ztl <- ztl(L)
  above <- L$z >= L$ztl
  forest_above <- if (any(above)) mean(L$f[above]) else NA_real_
  # forest left beyond the transition (more than half its width above the unlowered line): the test
  # of a real treeline
  beyond <- L$z >= L$ztl + st$margin_m + width / 2
  forest_beyond <- if (sum(beyond) >= 100) mean(L$f[beyond]) else NA_real_
  tundra_share <- mean(above)
  D0 <- data.frame(n = c(0, 0.25, -0.25, 0, 0), e = c(0, 0, 0, 0.25, -0.25), x = 0, y = 0)
  zl <- ztl(D0)
  params <- data.frame(lowland_share = m, fit_from_m = z_peak, a = b[1], b_elev_per_100m = b[2], b_northness = b[3], b_eastness = b[4],
                       b_x_per_10km = if (isTRUE(st$spatial)) b[5] else NA, b_y_per_10km = if (isTRUE(st$spatial)) b[6] else NA,
                       z_ref = z0, width_m = width, level = st$level, margin_m = st$margin_m,
                       z_mean = mean(L$ztl), z_flat = zl[1], z_north = zl[2], z_south = zl[3], z_east = zl[4], z_west = zl[5],
                       forest_share_above = forest_above, forest_share_beyond = forest_beyond,
                       tundra_share = tundra_share, n_land_cells = nrow(L))
  if (width > st$max_width_m) return(fail(sprintf("transition %.0f m wide > %.0f m", width, st$max_width_m), params))
  if (!is.finite(forest_beyond) || forest_beyond > st$max_forest_above)
    return(fail(sprintf("forest share beyond the transition %.2f > %.2f", forest_beyond, st$max_forest_above), params))
  if (tundra_share < st$min_tundra_share) return(fail(sprintf("tundra share %.2f < %.2f", tundra_share, st$min_tundra_share), params))
  if (tundra_share > 0.995) return(fail("no forest belt below the line", params))

  # tundra raster and polygons
  Vz <- V; Vz$ztl <- ztl(Vz)
  tv <- ifelse(V$land & is.finite(V$z), as.numeric(V$z >= Vz$ztl), NA)
  tundra <- terra::rast(elev, vals = tv); names(tundra) <- "tundra"
  pol <- terra::as.polygons(terra::ifel(tundra == 1, 1, NA), dissolve = TRUE)
  pol <- sf::st_as_sf(terra::disagg(pol))
  pol <- pol[as.numeric(sf::st_area(pol)) >= st$min_polygon_m2, ]
  pol <- sf::st_simplify(pol, dTolerance = r / 2)
  pol$area_km2 <- round(as.numeric(sf::st_area(pol)) / 1e6, 4)
  pol <- pol[, "area_km2"]
  params <- cbind(data.frame(detected = TRUE, reason = ""), params)
  if (write) {
    utils::write.csv(params, rpath(ls, "treeline.csv"), row.names = FALSE)
    terra::writeRaster(tundra, rpath(ls, "tundra.tif"), overwrite = TRUE, datatype = "INT1U", gdal = "COMPRESS=DEFLATE")
    f <- rpath(ls, "tundra.gpkg"); if (file.exists(f)) unlink(f)
    sf::st_write(pol, f, quiet = TRUE)
  }
  msg("%s: treeline at %.0f m on average (north-facing %.0f, south-facing %.0f m; transition %.0f m wide); tundra %.0f %% of the land, forest share above the line %.2f",
      ls$site_name, params$z_mean, params$z_north, params$z_south, width, 100 * tundra_share, forest_above)
  out$detected <- TRUE; out$params <- params; out$tundra <- tundra; out$polygons <- pol
  invisible(out)
}

# the tundra mask (cells, TRUE above the line) for the sampling and the maps, or NULL (no mask)
treeline_cells <- function(ls, recompute = FALSE) {
  if (!identical(forest_mask_of(ls), "treeline")) return(NULL)
  f <- rfile(ls, "tundra.tif")
  if (recompute || !file.exists(f)) {
    tl <- find_treeline(ls)
    if (!tl$detected) return(NULL)
    v <- terra::values(tl$tundra, mat = FALSE)
  } else {
    p <- read_csv_any(rfile(ls, "treeline.csv"))
    if (!isTRUE(as.logical(p$detected[1]))) return(NULL)
    v <- terra::values(terra::rast(f), mat = FALSE)
  }
  v %in% 1
}

# the forest mask asked for: "forest", "treeline" or "none" (older settings: treeline$mask, esalc_exclude)
forest_mask_of <- function(ls) {
  sp <- ls$settings$pixels
  fm <- sp$forest_mask
  if (isTRUE(sp$treeline$mask)) return("treeline")
  if (is.null(fm)) return(if (1 %in% sp$esalc_exclude) "forest" else "none")      # landscapes made before the setting
  match.arg(fm, c("forest", "treeline", "none"))
}
