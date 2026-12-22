#' Sample the pixels of a landscape
#'
#' Chooses the 30 m pixels whose daily snow cover kinos reconstructs: optional study points plus a
#' stratified random sample (equal-interval classes of elevation x snow-cover duration x northness,
#' so that rare classes such as late snowbeds are well represented). Random pixels lie on a thinned
#' lattice (every `thin_step`th row and column). The latest-melting tail (top 5 % of snow-cover
#' duration by default) is a separate stratum with a fixed number of pixels. Pixels of excluded land
#' cover (and those within `esalc_buffer_px` pixels of it) and near glacier outlines are not sampled.
#'
#' Masks (settings of the `pixels` group, used by every later step: maps, snow-covered area, analyses):
#' * `forest_mask = "forest"` (default): WorldCover forest is left out;
#' * `"treeline"`: the land below an elevational treeline ([find_treeline()]) is left out, forest above
#'   it kept; where no clear treeline is found, the forest is left out instead;
#' * `"none"`: no forest mask (with a warning: under a canopy, evergreen conifers above all, kinos is not
#'   reliable);
#' * `water_mask = TRUE` (default): water is left out; `FALSE` keeps it, with a warning that kinos has
#'   not been built or validated for ice dynamics.
#' Cropland and built-up land (`esalc_exclude`) are always left out, all with a buffer of
#' `esalc_buffer_px` pixels.
#'
#' Static context per pixel: elevation, slope, northness, eastness, a late-spring clear-sky
#' radiation index, topographic position at ~150 m and ~1 km, snow-cover duration, land cover and
#' position. Pixels are grouped into clusters of similar, nearby pixels that share year anomalies in
#' the reconstruction.
#'
#' The season regime and start of the hydrological year are detected here when they are `"auto"`
#' in the settings (from snowman's snow climatology; see the `season` settings) and stored in the
#' landscape.
#'
#' @param ls A landscape from [kinos_landscape()].
#' @param points Optional study points (sf, SpatVector or a vector file), sampled in addition.
#' @param id_col Column of `points` with their ids.
#' @param n Number of random pixels (the late-melting tail included; study points come on top). NULL
#'   (default): the setting `n_random` (1000). Capped at the setting `max_random` (10000; raise it
#'   with `kinos_settings(max_random = ...)` if you need more). The later steps (observations, daily
#'   model, reconstruction) take roughly proportionally longer and more memory. The value used is
#'   stored in the landscape's settings. Fewer pixels are sampled if the landscape has fewer valid
#'   cells on the thinned lattice (`thin_step`).
#' @return The landscape, invisibly; `pixels.rds` in its folder and `results/diagnostics/season.csv` (read the pixels
#'   with [read_pixels()]).
#' @export
sample_pixels <- function(ls, points = NULL, id_col = NULL, n = NULL) {
  check_landscape(ls)
  cap <- ls$settings$pixels$max_random
  if (is.null(cap)) cap <- kinos_defaults()$pixels$max_random
  if (!is.null(n)) {
    if (length(n) != 1 || !is.finite(n) || n < 1) stop("`n` must be one positive number")
    ls$settings$pixels$n_random <- as.integer(round(n))
  }
  if (ls$settings$pixels$n_random > cap) {
    msg("%d random pixels asked for; capped at max_random = %d (raise it with kinos_settings(max_random = ...))",
        ls$settings$pixels$n_random, cap)
    ls$settings$pixels$n_random <- as.integer(cap)
  }
  s <- ls$settings; sp <- s$pixels
  set.seed(s$seed)
  L <- landscape_layers(ls, recompute_treeline = TRUE)
  V <- L$V; valid <- L$valid
  msg("%s: %d valid cells of %d", ls$site_name, sum(valid), length(valid))

  # ---- study points
  pts <- NULL
  if (!is.null(points)) {
    p <- points
    if (is.character(p)) p <- sf::st_read(p, quiet = TRUE)
    if (inherits(p, "SpatVector")) p <- sf::st_as_sf(p)
    p <- sf::st_transform(p, sf::st_crs(terra::crs(L$stack)))
    cell <- terra::cellFromXY(L$stack, sf::st_coordinates(p)[, 1:2, drop = FALSE])
    keep <- !is.na(cell) & !is.na(V$elev[cell])
    if (any(keep)) {
      id <- if (!is.null(id_col)) as.character(p[[id_col]]) else as.character(seq_len(nrow(p)))
      pts <- data.frame(cell = cell[keep], point_id = id[keep], type = "study")
      pts <- pts[!duplicated(pts$cell), ]
    }
    msg("Study points in the landscape: %d of %d", if (is.null(pts)) 0L else nrow(pts), nrow(p))
  }

  # ---- stratified random pixels
  cls <- function(v, k) {
    r <- range(v, na.rm = TRUE)
    if (diff(r) == 0) return(rep(1L, length(v)))
    as.integer(cut(v, breaks = seq(r[1], r[2], length.out = k + 1), include.lowest = TRUE))
  }
  V$stratum <- NA_integer_
  V$stratum[valid] <- as.integer(interaction(cls(V$elev[valid], sp$strata$elevation),
                                             cls(V$scd[valid], sp$strata$scd),
                                             cls(V$northness[valid], sp$strata$northness), drop = TRUE))
  tail_q <- stats::quantile(V$scd[valid], sp$late_tail$quantile, na.rm = TRUE)
  in_tail <- valid & V$scd >= tail_q
  V$stratum[in_tail] <- max(V$stratum, na.rm = TRUE) + 1L
  cand <- which(valid & V$row %% sp$thin_step == 0 & V$col %% sp$thin_step == 0 & !(V$cell %in% pts$cell))
  cand_tail <- cand[in_tail[cand]]
  n_tail <- min(sp$late_tail$n, ceiling(sp$n_random / 10))   # at most a tenth of the sample
  if (length(cand_tail) < n_tail) cand_tail <- which(in_tail & !(V$cell %in% pts$cell))
  pick_tail <- if (length(cand_tail) <= n_tail) cand_tail else sample(cand_tail, n_tail)
  cand <- cand[!in_tail[cand]]
  n_main <- max(0, sp$n_random - length(pick_tail))
  st <- split(cand, V$stratum[cand])
  per <- ceiling(n_main / max(1, length(st)))
  pick <- unlist(lapply(st, function(ix) if (length(ix) <= per) ix else sample(ix, per)), use.names = FALSE)
  if (length(pick) > n_main) pick <- sample(pick, n_main)
  if (length(pick) < n_main) {
    rest <- setdiff(cand, pick)
    pick <- c(pick, rest[sample.int(length(rest), min(length(rest), n_main - length(pick)))])
  }
  if (length(pick) < n_main)
    msg("Only %d random pixels available on the thinned lattice (thin_step = %d) instead of %d",
        length(pick) + length(pick_tail), sp$thin_step, sp$n_random)
  pick <- c(pick, pick_tail)
  n_valid_str <- table(V$stratum[valid]); n_pick_str <- table(V$stratum[pick])
  rnd <- data.frame(cell = V$cell[pick], point_id = NA_character_, type = rep("random", length(pick)))
  rnd$design_w <- as.numeric(n_valid_str[as.character(V$stratum[pick])] / n_pick_str[as.character(V$stratum[pick])])

  pixels <- rbind(if (!is.null(pts)) cbind(pts, design_w = NA_real_), rnd)
  pixels <- cbind(pixels, V[pixels$cell, c("row", "col", "x", "y", "elev", "slope", "northness", "eastness",
                                           "rad_may", "tpi_s", "tpi_l", "scd", "esalc", "stratum")])
  pixels$in_mask <- valid[pixels$cell]
  e <- as.vector(terra::ext(L$stack))
  pixels$x_rel <- (pixels$x - e[["xmin"]]) / 1000
  pixels$y_rel <- (pixels$y - e[["ymin"]]) / 1000
  for (v in c("tpi_s", "tpi_l", "rad_may")) pixels[[v]][is.na(pixels[[v]])] <- 0
  pixels$scd[is.na(pixels$scd)] <- stats::median(pixels$scd, na.rm = TRUE)
  pixels$pix <- seq_len(nrow(pixels))

  # ---- clusters of similar, nearby pixels
  K <- max(1, min(sp$n_clusters, floor(nrow(pixels) / 20)))
  Z <- scale(pixels[, c("elev", "scd", "northness", "tpi_l", "rad_may")])
  Z[, "scd"] <- sp$cluster_scd_weight * Z[, "scd"]
  Z <- cbind(Z, sp$cluster_xy_weight * scale(pixels[, c("x_rel", "y_rel")]))
  Z[is.na(Z)] <- 0
  pixels$cluster <- if (K > 1) stats::kmeans(Z, centers = K, nstart = 10, iter.max = 50)$cluster else 1L

  # ---- elevation bands of the weather
  bm <- s$weather$band_m
  z0 <- floor(min(pixels$elev) / bm) * bm
  pixels$band <- as.integer(floor((pixels$elev - z0) / bm) + 1)
  info <- list(lon = L$lonlat[[1]], lat = L$lonlat[[2]], crs = terra::crs(L$stack), extent = e,
               z_bands = z0 + (seq_len(max(pixels$band)) - 0.5) * bm, n_clusters = K,
               mean_elev = mean(V$elev[valid]), n_valid = sum(valid), n_cells = L$n_cells,
               forest_mask = L$forest_mask, water_mask = L$water_mask)

  # ---- season regime
  ssn <- detect_season(L$sv, valid, info$lat, s)
  ls$detected$season <- list(regime = ssn$regime, hydro_start_month = as.integer(ssn$hydro_start_month))
  ls$detected$info <- info
  utils::write.csv(ssn, rpath(ls, "diagnostics", "season.csv"), row.names = FALSE)
  msg("Season: %s, hydrological year from 1 %s (%s)", ssn$regime, month.name[ssn$hydro_start_month], ssn$source)

  saveRDS(pixels, lpath(ls, "pixels.rds"))
  msg("Pixels: %d (%d study, %d random) in %d clusters; %d elevation bands; late-melting tail (scd >= %.0f d): %d",
      nrow(pixels), sum(pixels$type == "study"), sum(pixels$type == "random"), K, length(info$z_bands),
      tail_q, length(pick_tail))
  invisible(mark_done(ls, "pixels", n = nrow(pixels)))
}

#' Read the sampled pixels of a landscape
#'
#' @param ls A landscape after [sample_pixels()].
#' @return A data frame, one row per pixel (`pix`), with its cell, position, static context,
#'   cluster, elevation band and design weight (`design_w`: valid cells the pixel stands for).
#' @export
read_pixels <- function(ls) {
  f <- lpath(ls, "pixels.rds")
  if (!file.exists(f)) stop("No pixels for ", ls$site_name, ": run sample_pixels() first")
  readRDS(f)
}

# Hydrological-year start month and regime of a landscape (detected, else the settings, else Sep)
season_of <- function(ls) {
  d <- ls$detected$season
  hs <- d$hydro_start_month %||% ls$settings$season$hydro_start_month
  if (identical(hs, "auto")) hs <- 9L
  list(regime = d$regime %||% (if (identical(ls$settings$season$regime, "auto")) "seasonal" else ls$settings$season$regime),
       start = as.integer(hs))
}

# ---- static layers and sampling mask ------------------------------------------------------------------
# snow variables, terrain, late-spring radiation index, topographic position; cells excluded by land
# cover (with buffer) and glacier outlines (with buffer)
landscape_layers <- function(ls, buffer_px = ls$settings$pixels$esalc_buffer_px, recompute_treeline = FALSE) {
  sp <- ls$settings$pixels
  sv <- terra::rast(ls$snow_vars)
  elev <- sv$elevation
  ter <- terra::terrain(elev, v = c("slope", "aspect"), unit = "radians")
  ter <- terra::ifel(is.na(ter), 0, ter)
  north <- cos(ter$aspect) * sin(ter$slope)
  east  <- sin(ter$aspect) * sin(ter$slope)
  tpi_s <- elev - terra::focal(elev, w = 5, fun = "mean", na.rm = TRUE)
  tpi_l <- elev - terra::focal(elev, w = 33, fun = "mean", na.rm = TRUE)

  # late-spring clear-sky direct-beam radiation on the slope relative to flat ground (+25 % diffuse):
  # mid-May in the northern, mid-November in the southern extratropics, the equinox in the tropics
  ctr <- terra::vect(matrix(c(mean(as.vector(terra::ext(sv))[1:2]), mean(as.vector(terra::ext(sv))[3:4])), 1),
                     crs = terra::crs(sv))
  lonlat <- terra::crds(terra::project(ctr, "EPSG:4326"))[1, ]
  lat_r <- lonlat[2] * pi / 180
  decl <- solar_decl(if (abs(lonlat[2]) < 23.5) 80 else if (lonlat[2] > 0) 135 else 319)
  num <- terra::rast(elev, vals = 0); den <- 0
  for (h in seq(0.5, 23.5, by = 1)) {
    H <- (h - 12) * 15 * pi / 180
    s_el <- sin(lat_r) * sin(decl) + cos(lat_r) * cos(decl) * cos(H)
    if (s_el <= sin(2 * pi / 180)) next
    az <- (atan2(-sin(H), tan(decl) * cos(lat_r) - sin(lat_r) * cos(H)) * 180 / pi) %% 360
    tau <- 0.7^((1 / s_el)^0.678)
    num <- num + tau * terra::clamp(terra::shade(ter$slope, ter$aspect, angle = asin(s_el) * 180 / pi,
                                                 direction = az), lower = 0)
    den <- den + tau * s_el
  }
  rad_may <- 0.75 * num / den + 0.25

  stack <- c(elev, ter$slope, north, east, rad_may, tpi_s, tpi_l, sv$scd, sv$esalc)
  names(stack) <- c("elev", "slope", "northness", "eastness", "rad_may", "tpi_s", "tpi_l", "scd", "esalc")
  V <- as.data.frame(terra::values(stack))
  V$cell <- seq_len(terra::ncell(stack))
  rc <- terra::rowColFromCell(stack, V$cell); V$row <- rc[, 1]; V$col <- rc[, 2]
  xy <- terra::xyFromCell(stack, V$cell); V$x <- xy[, 1]; V$y <- xy[, 2]
  # cells where snow is rare: snowman leaves their snow-cover duration out (too few snowy observations for
  # its fit); with rare_snow_min_days they are kept, with the raw duration (scd_raw), where snow was seen
  # on at least that many days a year
  rs <- ls$settings$pixels$rare_snow_min_days
  if (!is.null(rs) && "scd_raw" %in% names(sv)) {
    raw <- terra::values(sv$scd_raw, mat = FALSE)
    add <- is.na(V$scd) & !is.na(V$elev) & !is.na(raw) & raw >= rs
    V$scd[add] <- raw[add]
    if (any(add) && isTRUE(recompute_treeline)) msg("Rarely snowy cells (snowman's scd missing, snow seen on >= %g days a year): %d added", rs, sum(add))
  }

  # land-cover classes left out: the forest (unless the treeline or no mask is asked for), water (unless
  # water_mask = FALSE) and the further classes of esalc_exclude; older settings give them all there
  fm <- forest_mask_of(ls)
  tc <- if (fm == "treeline") treeline_cells(ls, recompute = recompute_treeline) else NULL
  if (fm == "treeline" && is.null(tc)) {
    if (recompute_treeline) msg("Forest mask: no clear treeline, so the forest is masked instead")
    fm <- "forest"
  }
  water <- if (is.null(sp$water_mask)) 8 %in% sp$esalc_exclude else isTRUE(sp$water_mask)
  ex_cls <- unique(c(setdiff(sp$esalc_exclude, if (is.null(sp$forest_mask)) integer(0) else c(1, 8)),
                     if (fm == "forest") 1, if (water) 8))
  if (recompute_treeline) {
    if (fm == "none") warning("forest_mask = \"none\": forest pixels are sampled, but kinos is not reliable under a canopy ",
                              "(the ground is hidden from the satellite, evergreen conifers above all)", call. = FALSE)
    if (!water) warning("water_mask = FALSE: lakes and sea are sampled, but the kinos workflow has not been built ",
                        "or validated for ice dynamics", call. = FALSE)
  }
  excl <- V$esalc %in% ex_cls
  near <- excl
  if (isTRUE(buffer_px > 0)) {
    bcls <- sp$esalc_buffer_classes %||% ex_cls
    er <- terra::rast(elev, vals = as.numeric(V$esalc %in% bcls))
    near <- excl | terra::values(terra::focal(er, w = 2 * buffer_px + 1, fun = "max", na.rm = TRUE))[, 1] == 1
  }
  valid <- !is.na(V$elev) & !is.na(V$scd) & !near
  # inside the area of the landscape
  inside <- !is.na(terra::values(terra::rasterize(terra::vect(ls$aoi), elev, touches = TRUE))[, 1])
  valid <- valid & inside

  if (!is.null(sp$glacier_polygons)) {
    gl <- sp$glacier_polygons
    if (is.character(gl)) gl <- sf::st_read(gl, quiet = TRUE)
    if (inherits(gl, "SpatVector")) gl <- sf::st_as_sf(gl)
    gl <- sf::st_make_valid(sf::st_transform(gl, sf::st_crs(terra::crs(sv))))
    gr <- terra::rasterize(terra::vect(sf::st_buffer(gl, sp$glacier_buffer_m)), elev, touches = TRUE, background = 0)
    ng <- terra::values(gr)[, 1] == 1
    msg("Glacier outlines: %d valid cells within %d m excluded", sum(valid & ng), sp$glacier_buffer_m)
    valid <- valid & !ng
  }
  if (!is.null(tc)) {
    if (recompute_treeline) msg("Treeline: %d valid cells below the line excluded", sum(valid & !tc))
    valid <- valid & tc
  }
  list(sv = sv, stack = stack, V = V, valid = valid, lonlat = lonlat, n_cells = sum(!is.na(V$elev) & inside),
       forest_mask = fm, water_mask = water)
}

# ---- sun geometry -----------------------------------------------------------------------------------
solar_decl <- function(doy) 23.44 * pi / 180 * sin(2 * pi * (284 + doy) / 365)
noon_elevation <- function(lat_deg, doy) {
  lat <- lat_deg * pi / 180
  asin(pmin(1, pmax(-1, sin(lat) * sin(solar_decl(doy)) + cos(lat) * cos(solar_decl(doy))))) * 180 / pi
}
day_length <- function(lat_deg, doy) {
  x <- -tan(lat_deg * pi / 180) * tan(solar_decl(doy))
  24 / pi * acos(pmin(1, pmax(-1, x)))
}

# ---- season regime ----------------------------------------------------------------------------------
#   seasonal   a snow season with a snow-free period every year at most pixels; the hydrological year
#              starts 1 September where the snow minimum falls in May-October, else 1 March
#   aseasonal  no regular melt season: calendar year, snow probabilities and snow-day sums only
# from snowman's pixel-wise snow climatology (max/min snow probability and the day of the minimum);
# fixed values in the settings take precedence
detect_season <- function(sv, valid, lat, s) {
  sc <- s$season
  ev <- data.frame(regime = NA_character_, hydro_start_month = NA_integer_, source = NA_character_, lat = lat,
                   snowy_share = NA, melt_share = NA, amplitude = NA, min_month = NA)
  if (!identical(sc$regime, "auto") && !identical(sc$hydro_start_month, "auto")) {
    ev$regime <- sc$regime; ev$hydro_start_month <- as.integer(sc$hydro_start_month); ev$source <- "settings"
    return(ev)
  }
  if (all(c("max_snow_prop", "min_snow_prop", "min_snow_doy") %in% names(sv))) {
    sc4 <- if ("scd_raw" %in% names(sv)) "scd_raw" else "scd"
    v <- terra::values(sv[[c("max_snow_prop", "min_snow_prop", "min_snow_doy", sc4)]])[valid, , drop = FALSE]
    snowy <- (!is.na(v[, 1]) & v[, 1] >= 0.5) | (!is.na(v[, 4]) & v[, 4] >= 0.98 * 365)
    ev$snowy_share <- mean(snowy)
    fit <- snowy & !is.na(v[, 1])
    if (sum(fit) >= 20) {
      ev$melt_share <- mean(v[fit, 2] < 0.5)
      ev$amplitude <- stats::median(v[fit, 1] - v[fit, 2])
      a <- v[fit & v[, 2] < 0.5, 3] * 2 * pi / 365
      if (length(a)) ev$min_month <- as.integer(format(as.Date("2001-01-01") +
        round((atan2(mean(sin(a)), mean(cos(a))) %% (2 * pi)) * 365 / (2 * pi)), "%m"))
    }
  }
  seasonal <- if (!is.na(ev$melt_share)) {
    ev$source <- "snowman climatology"
    ev$snowy_share >= sc$min_snowy_share && ev$melt_share >= sc$min_melt_share && ev$amplitude >= sc$min_amplitude
  } else { ev$source <- "latitude"; abs(lat) >= 23.5 }
  mm <- if (!is.na(ev$min_month)) ev$min_month else if (lat >= 0) 8 else 2
  ev$regime <- if (!identical(sc$regime, "auto")) sc$regime else if (seasonal) "seasonal" else "aseasonal"
  ev$hydro_start_month <- if (!identical(sc$hydro_start_month, "auto")) as.integer(sc$hydro_start_month) else
    if (ev$regime == "aseasonal") 1L else if (mm %in% 5:10) 9L else 3L
  ev
}
