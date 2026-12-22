# Terrain predictors of the sampled pixels for snow_drivers(): wind shelter, sky-view factor, distance
# to the sea (besides the static context of sample_pixels())

#' Terrain predictors of the sampled pixels
#'
#' Computed from the elevation of snowman's snow variables at the cells of the sampled pixels:
#' * `wind_shelter` (degrees): Winstral's upwind maximum slope Sx, the largest upward angle from the
#'   pixel to the terrain within `shelter_m` in the direction the wind comes from (positive: sheltered,
#'   behind a rise, where drifts form; negative: exposed, scoured). Per 22.5-degree sector the mean over
#'   three directions (-7.5, 0, +7.5 degrees), weighted by the sector's share of the drift potential of the
#'   image years ([wind_climate()], [read_wind_rose()]); without wind data the mean over all sectors
#'   (then a directionless shelter index; `shelter_weighted` FALSE).
#' * `sky_view` (0-1): the sky-view factor relative to the horizontal, 1 - mean over `svf_dirs`
#'   directions of sin(horizon angle) (horizon angles below 0 count as 0), horizon searched within
#'   `svf_m`: deep valleys and gullies see less sky (less longwave loss at night, less diffuse light).
#' * `log_dist_sea`: log10 of the distance (m, + 30) to the sea: water at sea level (as the shoreline
#'   rule: level at most `shore_max_water_elev`, 10 m) of at least `sea_min_km2` (`maps` settings) or
#'   reaching the edge of the raster; NA when there is no sea in the raster.
#' Rays stop at the edge of the raster, so near the edge shelter and horizon are judged from the part
#' inside (`edge_share`: share of the horizon rays that reached the edge before `svf_m`).
#'
#' @param ls A landscape after [sample_pixels()].
#' @param shelter_m,svf_m Search distances (m).
#' @param svf_dirs Directions of the horizon search.
#' @return Data frame, one row per pixel (`pix`), also saved as `results/terrain_predictors.csv`.
#' @export
terrain_predictors <- function(ls, shelter_m = 300, svf_m = 1000, svf_dirs = 16) {
  check_landscape(ls)
  px <- read_pixels(ls)
  sv <- terra::rast(ls$snow_vars)
  Z <- terra::as.matrix(sv$elevation, wide = TRUE)
  res <- mean(terra::res(sv))
  rose <- read_wind_rose(ls, "image_years")
  weighted <- !is.null(rose) && all(is.finite(rose$share))
  shares <- if (weighted) rose$share else rep(1 / 16, 16)
  # sectors with no cells upwind (a pixel at the raster edge) are left out and the rest re-weighted
  sh <- 0; wsum <- 0
  for (k in 0:15) {
    if (shares[k + 1] <= 0) next
    a <- vapply(c(-7.5, 0, 7.5), function(o) ray_max_angle(Z, px$row, px$col, k * 22.5 + o, shelter_m, res)$angle,
                numeric(nrow(px)))
    a <- rowMeans(a, na.rm = TRUE); ok <- is.finite(a)
    sh <- sh + shares[k + 1] * ifelse(ok, a, 0); wsum <- wsum + shares[k + 1] * ok
  }
  sh <- ifelse(wsum > 0, sh / wsum, NA_real_)
  azs <- seq(0, 360 - 360 / svf_dirs, length.out = svf_dirs)
  rays <- lapply(azs, function(az) ray_max_angle(Z, px$row, px$col, az, svf_m, res))
  hz <- vapply(rays, function(r) { a <- r$angle; a[!is.finite(a)] <- 0; sin(pmax(a, 0) * pi / 180) }, numeric(nrow(px)))
  svf <- 1 - rowMeans(hz)
  edge_sh <- rowMeans(vapply(rays, function(r) as.numeric(r$edge), numeric(nrow(px))))
  mc <- ls$settings$maps %||% kinos_defaults()$maps
  so <- ls$settings$observations %||% kinos_defaults()$observations
  ds <- sea_distance_level(sv, mc$sea_min_km2 %||% 10, so$shore_max_water_elev %||% 10)
  out <- data.frame(pix = px$pix, wind_shelter = sh, sky_view = svf,
                    log_dist_sea = if (is.null(ds)) NA_real_ else log10(ds[px$cell] + 30),
                    shelter_weighted = weighted, edge_share = edge_sh)
  utils::write.csv(out, rpath(ls, "terrain_predictors.csv"), row.names = FALSE)
  msg("%s: terrain predictors: wind shelter %s (median %.1f deg, p10-p90 %.1f..%.1f), sky view median %.3f%s",
      ls$site_name, if (weighted) "weighted by the drift rose of the image years" else "over all directions (no wind data)",
      stats::median(sh, na.rm = TRUE), stats::quantile(sh, 0.1, na.rm = TRUE), stats::quantile(sh, 0.9, na.rm = TRUE),
      stats::median(svf, na.rm = TRUE),
      if (is.null(ds)) "; no sea in the raster" else sprintf(", distance to the sea median %.1f km", stats::median(ds[px$cell], na.rm = TRUE) / 1000))
  out
}

# Largest elevation angle (degrees) from each start cell to the terrain along azimuth `az` (degrees from
# north, clockwise) within `max_m`; `edge`: the ray left the raster before max_m. Z: elevation matrix
# (rows from north), rows / cols of the start cells. Nearest cells, steps of one cell.
ray_max_angle <- function(Z, rows, cols, az, max_m, res) {
  nr <- nrow(Z); nc <- ncol(Z)
  z0 <- Z[cbind(rows, cols)]
  best <- rep(-90, length(rows)); edge <- rep(FALSE, length(rows))
  dx <- sin(az * pi / 180); dy <- -cos(az * pi / 180)   # row index grows southwards
  for (k in seq_len(floor(max_m / res))) {
    r <- round(rows + dy * k); cc <- round(cols + dx * k)
    inside <- r >= 1 & r <= nr & cc >= 1 & cc <= nc
    edge <- edge | !inside
    j <- which(inside)
    if (!length(j)) break
    z <- Z[cbind(r[j], cc[j])]
    ang <- atan2(z - z0[j], k * res) * 180 / pi
    ok <- is.finite(ang)
    best[j[ok]] <- pmax(best[j[ok]], ang[ok])
  }
  best[best == -90] <- NA
  list(angle = best, edge = edge)
}

# Distance (m) of every cell to the sea: water patches whose level (low 5 % of their elevation, or of the
# land next to them) is at most max_elev, of at least min_km2 or reaching the raster edge; NULL if none
sea_distance_level <- function(sv, min_km2, max_elev) {
  wat <- terra::values(sv$esalc, mat = FALSE) %in% 8
  if (!any(wat)) return(NULL)
  nr <- terra::nrow(sv); nc <- terra::ncol(sv)
  pt <- terra::values(terra::patches(terra::rast(sv$esalc, vals = ifelse(wat, 1, NA)), directions = 8), mat = FALSE)
  m <- matrix(pt, nr, nc, byrow = TRUE)
  edge <- unique(c(m[1, ], m[nr, ], m[, 1], m[, nc])); edge <- edge[!is.na(edge)]
  km2 <- table(pt) * prod(terra::res(sv)) / 1e6
  ids <- unique(c(as.numeric(names(km2))[km2 >= min_km2], edge))
  el <- terra::values(sv$elevation, mat = FALSE)
  lvl <- vapply(ids, function(i) water_level(pt, i, el, wat, nr, nc), numeric(1))
  ids <- ids[!is.na(lvl) & lvl <= max_elev]
  if (!length(ids)) return(NULL)
  big <- !is.na(pt) & pt %in% ids
  terra::values(terra::distance(terra::rast(sv$esalc, vals = ifelse(big, 1, NA))), mat = FALSE)
}

# level of water patch i: the low 5 % of its elevation, or of the land right next to it
water_level <- function(pt, i, el, wat, nr, nc) {
  w <- !is.na(pt) & pt == i
  z <- el[w]
  if (!any(is.finite(z))) z <- el[box_sum(w, nr, nc, 1) > 0 & !wat]
  if (any(is.finite(z))) stats::quantile(z, 0.05, na.rm = TRUE, names = FALSE) else NA_real_
}
