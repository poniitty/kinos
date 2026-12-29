#' Prepare the snow observations of the sampled pixels
#'
#' Reads the snowman classification of every scene at the sampled pixels. Scene quality control:
#' * the scenes are at their place thanks to snowman's geolocation check, whose result is taken over first. At sites
#'   without it, scenes that fail kinos' own [check_geolocation()] are left out and its shifts are applied; if that
#'   check has not been run, a warning is given (setting `use_geolocation`);
#' * scenes with more than `qc_max_na` missing data or a mean classification confidence below
#'   `qc_min_cert` are left out;
#' * partly snow-covered scenes whose snow map is negatively correlated with the snow-cover duration
#'   of the place are left out (unless their water map agrees with permanent water).
#'
#' Each kept scene gives, per clear pixel (class 1-3), a soft snow label and a weight:
#' `y = snow / (land + water + snow)`, `w = (land + water + snow) / 100` (the share not attributed to
#' cloud or artificial surfaces). Observations with `w < min_label_w` are dropped. With the setting
#' `geo_weight` (e.g. 0.6), the weight of a tested scene is also scaled by `min(1, r0 / geo_weight)`
#' (`r0`: its correlation with its reference in kinos' own [check_geolocation()]), so scenes that match their
#' place poorly count less. snowman's check has no `r0`: the setting then has no effect.
#'
#' Shoreline splash (setting `shore_filter`): breaking waves and foam on rough sea shores are often
#' classified as snow. A snow label at a cell within `shore_px` pixels of the sea (a water body of at
#' least `shore_min_km2`, or one that reaches the edge of the snow-variable raster, whose water level is
#' at most `shore_max_water_elev` m; lakes above sea level are not tested) is dropped
#' when, in the same scene, the land behind the shore (land cells within `shore_context_px` pixels,
#' outside the shore band) is clear and nearly snow-free (snow share below `shore_max_context_snow`) and
#' the adjacent water is open (classified as water, not snow). Snow on the shore with snow on the land
#' behind it, or on ice-covered water, is kept. With the default pixel buffer (`esalc_buffer_px = 1`)
#' few sampled cells are on the shore, but the rule matters when water and shore cells are sampled.
#'
#' @param ls A landscape after [sample_pixels()].
#' @param workers Parallel R processes (default: `threads` of the settings).
#' @return The landscape, invisibly; `obs.rds` (one row per pixel and scene) and `scenes.rds` (QC per
#'   scene) in its folder.
#' @export
prepare_observations <- function(ls, workers = NULL) {
  check_landscape(ls)
  so <- ls$settings$observations
  if (isTRUE(so$use_geolocation) && !is.null(snowman_geolocation(ls))) ls <- check_geolocation(ls)
  pixels <- read_pixels(ls)
  hs <- season_of(ls)$start
  sc <- read_csv_any(ls$scene_table); sc$date <- as.Date(sc$date)
  cls_dir <- file.path(ls$site_dir, "classifications")
  sc <- sc[order(sc$date), c("file", "date"), drop = FALSE]
  # every scene of snowman's scene table stays in scenes.rds, with the reason when it is not used
  sc$classified <- file.exists(file.path(cls_dir, sc$file))
  sc$scene <- seq_len(nrow(sc))
  sc$shift_x <- 0L; sc$shift_y <- 0L; sc$geo_ok <- TRUE; sc$r0 <- NA_real_

  if (isTRUE(so$use_geolocation) && ls$sensor == "landsat") {
    if (file.exists(lpath(ls, "geolocation.csv"))) {
      g <- read_geolocation(ls)
      m <- match(sc$file, g$file)
      has <- !is.na(m)
      sc$geo_ok[has] <- g$ok[m[has]]
      sc$shift_x[has] <- as.integer(g$shift_x[m[has]]); sc$shift_y[has] <- as.integer(g$shift_y[m[has]])
      sc$r0[has] <- g$r0[m[has]]
      if (any(!has)) warning(sum(!has), " scene(s) are not in geolocation.csv (kept unchecked)", call. = FALSE)
      if (!all(g$evidence %in% "snowman"))
        msg("Geolocation: %d scene(s) left out, %d registered (shifted)", sum(!sc$geo_ok), sum(sc$shift_x != 0 | sc$shift_y != 0))
      if (!is.null(so$geo_weight) && all(is.na(sc$r0)))
        warning("geo_weight has no effect: the geolocation check is snowman's, which gives no r0", call. = FALSE)
    } else warning("No geolocation check: misplaced scenes are kept. Run snowman::locate_landsat() (0.3.0 or later) ",
                   "before the classification, or check_geolocation(), which needs the raw images", call. = FALSE)
  }

  sv <- terra::rast(ls$snow_vars)
  shore <- if (isTRUE(so$shore_filter)) shore_layers(sv, pixels$cell, so) else NULL
  if (!is.null(shore)) msg("Shoreline: %d of %d sampled pixels within %d px of the sea (splash test)",
                           sum(shore$is_shore[pixels$cell]), nrow(pixels), so$shore_px)
  jobs <- lapply(seq_len(nrow(sc)), function(k) list(
    file = file.path(cls_dir, sc$file[k]), sx = sc$shift_x[k], sy = sc$shift_y[k],
    run = sc$geo_ok[k] && sc$classified[k], why = if (!sc$classified[k]) "no classification file" else "geolocation"))
  if (any(!sc$classified))
    msg("%d of %d scenes in the scene table have no classification file (not classified by snowman)",
        sum(!sc$classified), nrow(sc))
  msg("%s: reading %d scenes at %d pixels", ls$site_name, sum(sc$classified & sc$geo_ok), nrow(pixels))
  res <- run_parallel(jobs, obs_read_scene, workers %||% ls$settings$threads, sv_file = ls$snow_vars,
                      cells = pixels$cell, so = so[c("qc_max_na", "qc_min_cert", "min_label_w", "shore_max_context_snow")],
                      shore = shore, helpers = c("shore_splash", "box_sum"))
  qc <- do.call(rbind, lapply(res, `[[`, "qc"))
  scenes <- cbind(sc, qc)
  scenes$keep <- scenes$keep & scenes$geo_ok & scenes$classified
  scenes$reason <- ifelse(!scenes$classified, "no classification file",
                          ifelse(!scenes$geo_ok, "geolocation", scenes$reason))
  scenes$reason[scenes$keep] <- ""
  err <- grepl("^error:", scenes$reason)
  if (any(err)) warning(sum(err), " of ", nrow(scenes), " scenes failed with an error and were left out (",
                        names(sort(table(scenes$reason[err]), decreasing = TRUE))[1], "); see scenes.rds", call. = FALSE)
  obs <- do.call(rbind, lapply(seq_along(res), function(k) {
    o <- res[[k]]$obs
    if (is.null(o) || !nrow(o) || !scenes$keep[k]) return(NULL)
    o$scene <- k; o
  }))
  if (is.null(obs) || !nrow(obs)) stop("No observations left after the scene quality control")
  if (!is.null(so$geo_weight)) {
    pk <- scenes$r0[obs$scene]
    f <- ifelse(is.na(pk), 1, pmin(1, pmax(pk, 0) / so$geo_weight))
    obs$w <- obs$w * f
    obs <- obs[obs$w >= so$min_label_w, ]
  }
  obs$date  <- scenes$date[obs$scene]
  obs$hyear <- hydro_year(obs$date, hs)
  obs$hday  <- hydro_day(obs$date, hs)
  obs$month <- as.integer(format(obs$date, "%m"))
  obs <- obs[order(obs$pix, obs$date), c("pix", "scene", "date", "hyear", "hday", "month", "y", "w")]
  rownames(obs) <- NULL
  saveRDS(scenes, lpath(ls, "scenes.rds"))
  saveRDS(obs, lpath(ls, "obs.rds"))
  # the same, readable: one row per scene of the scene table, with the quality values and the reason
  sq <- scenes; sq$n_obs <- tabulate(obs$scene, nrow(scenes)); sq$reason[sq$keep] <- "kept"
  utils::write.csv(sq[, c("scene", "file", "date", "keep", "reason", "n_obs", "na_cvr", "snow_cvr", "avg_cert",
                          "cor_scd", "cor_wat", "n_splash", "shift_x", "shift_y", "r0")],
                   rpath(ls, "diagnostics", "scenes_qc.csv"), row.names = FALSE)
  npp <- tabulate(obs$pix, nrow(pixels))
  why <- table(scenes$reason[!scenes$keep])
  msg("Scenes kept: %d of %d%s; observations: %d; per pixel median %.0f (range %d-%d); hydrological years %d-%d",
      sum(scenes$keep), nrow(scenes),
      if (length(why)) paste0(" (left out: ", paste(sprintf("%s %d", names(why), as.integer(why)), collapse = ", "), ")") else "",
      nrow(obs), stats::median(npp), min(npp), max(npp), min(obs$hyear), max(obs$hyear))
  invisible(mark_done(ls, "observations", n_scenes = sum(scenes$keep), n_obs = nrow(obs)))
}

# One scene: quality control and the observations at the sampled cells (shifted where the scene is off)
obs_read_scene <- function(job, sv_file, cells, so, shore = NULL) {
  empty <- data.frame(na_cvr = NA_real_, snow_cvr = NA_real_, avg_cert = NA_real_, cor_scd = NA_real_,
                      cor_wat = NA_real_, n_splash = 0L, keep = FALSE, reason = "")
  if (!job$run) { empty$reason <- if (is.null(job$why)) "geolocation" else job$why; return(list(qc = empty, obs = NULL)) }
  tryCatch({
    s <- terra::rast(sv_file)
    r <- terra::rast(job$file)
    if (!terra::compareGeom(r, s, stopOnError = FALSE)) r <- terra::resample(r, s, method = "near")
    nc <- terra::ncol(r); nr <- terra::nrow(r)
    # a scene whose content is shift_x columns east and shift_y rows south of its place: the content of
    # cell (row, col) is read at (row + shift_y, col + shift_x). The quality control is done on the
    # moved scene, so that a displaced scene is compared with the snow variables of its true place.
    mv <- function(v) {
      if (job$sx == 0 && job$sy == 0) return(v)
      rr <- rep(seq_len(nr), each = nc) + job$sy; cc <- rep(seq_len(nc), times = nr) + job$sx
      inside <- rr >= 1 & rr <= nr & cc >= 1 & cc <= nc
      out <- v[NA_integer_][seq_along(v)]
      out[inside] <- v[(rr[inside] - 1) * nc + cc[inside]]
      out
    }
    V4 <- terra::values(r[[c("class", "land", "water", "snow")]])
    V4 <- apply(V4, 2, mv)
    cl <- V4[, "class"]
    cl[!is.na(cl) & cl > 3] <- NA
    na_cvr <- mean(is.na(cl))
    snow_cvr <- if (all(is.na(cl))) 0 else mean(cl == 3, na.rm = TRUE)
    cor0 <- function(a, b) { v <- suppressWarnings(stats::cor(a, b, use = "pairwise.complete.obs")); if (is.na(v)) 0.5 else v }
    cor_scd <- cor0(terra::values(s$scd, mat = FALSE), as.numeric(cl == 3))
    cor_wat <- cor0(as.numeric(terra::values(s$esalc, mat = FALSE) == 8), as.numeric(cl == 2))
    pm <- pmax(V4[, "land"], V4[, "water"], V4[, "snow"])
    avg_cert <- mean(pm[!is.na(cl)], na.rm = TRUE) / 100
    if (is.na(avg_cert)) avg_cert <- 0
    bad_pattern <- cor_scd < 0 & snow_cvr < 0.9 & snow_cvr > 0.01 & cor_wat < 0.8
    keep <- na_cvr < so$qc_max_na & avg_cert > so$qc_min_cert & !bad_pattern
    reason <- if (na_cvr >= so$qc_max_na) "missing data" else if (avg_cert <= so$qc_min_cert) "low confidence" else
      if (bad_pattern) "snow pattern" else ""
    qc <- data.frame(na_cvr = na_cvr, snow_cvr = snow_cvr, avg_cert = avg_cert, cor_scd = cor_scd,
                     cor_wat = cor_wat, n_splash = 0L, keep = keep, reason = reason)
    if (!keep) return(list(qc = qc, obs = NULL))
    v <- V4[cells, , drop = FALSE]
    tot <- v[, "land"] + v[, "water"] + v[, "snow"]
    clear <- !is.na(v[, "class"]) & v[, "class"] %in% 1:3 & !is.na(tot) & tot > 0
    obs <- data.frame(pix = which(clear), y = v[clear, "snow"] / tot[clear], w = pmin(tot[clear] / 100, 1))
    if (!is.null(shore) && any(shore$is_shore[cells[obs$pix]] & obs$y > 0.5)) {
      sp <- shore_splash(cl, shore, nr, nc, so$shore_max_context_snow)
      bad <- sp[cells[obs$pix]] & obs$y > 0.5
      qc$n_splash <- sum(bad)
      obs <- obs[!bad, , drop = FALSE]
    }
    list(qc = qc, obs = obs[obs$w >= so$min_label_w, ])
  }, error = function(e) { empty$reason <- paste("error:", conditionMessage(e)); list(qc = empty, obs = NULL) })
}

# ---- shoreline splash ---------------------------------------------------------------------------------
# Masks of the shore band of the sea (water bodies of at least shore_min_km2, or reaching the raster
# edge, whose water level is at most shore_max_water_elev m), the land behind it and the water next to
# it. NULL when no sampled cell is on such a shore.
shore_layers <- function(sv, cells, so) {
  nr <- terra::nrow(sv); nc <- terra::ncol(sv)
  wat <- terra::values(sv$esalc, mat = FALSE) %in% 8
  if (!any(wat)) return(NULL)
  pt <- terra::values(terra::patches(terra::rast(sv$esalc, vals = ifelse(wat, 1, NA)), directions = 8),
                      mat = FALSE)
  m <- matrix(pt, nr, nc, byrow = TRUE)
  edge_ids <- unique(c(m[1, ], m[nr, ], m[, 1], m[, nc]))
  cell_km2 <- prod(terra::res(sv)) / 1e6
  if (terra::is.lonlat(sv)) cell_km2 <- mean(terra::values(terra::cellSize(sv, unit = "km"), mat = FALSE))
  big_ids <- as.numeric(names(which(table(pt) * cell_km2 >= so$shore_min_km2)))
  ids <- unique(c(big_ids, edge_ids[!is.na(edge_ids)]))
  # only water at sea level: breaking waves and foam come from the sea, not from lakes. The level of a
  # water body is the low end (5 %) of its elevation, or of the land right next to it where the DEM
  # has no values on the water; on a cliff coast the shore itself may be high, but the water is not
  max_el <- so$shore_max_water_elev
  if (length(ids) && !is.null(max_el) && is.finite(max_el) && "elevation" %in% names(sv)) {
    el <- terra::values(sv$elevation, mat = FALSE)
    lvl <- vapply(ids, function(i) water_level(pt, i, el, wat, nr, nc), numeric(1))
    ids <- ids[!is.na(lvl) & lvl <= max_el]
  }
  large <- !is.na(pt) & pt %in% ids
  if (!any(large)) return(NULL)
  near <- box_sum(large, nr, nc, so$shore_px) > 0
  is_shore <- near & !wat
  if (!any(is_shore[cells])) return(NULL)
  list(is_shore = is_shore, context = !wat & !near, water = large, ctx_px = so$shore_context_px,
       wat_px = so$shore_px + 1L)
}

# Shore cells whose snow label looks like splash in this scene: the land behind them is clear and nearly
# snow-free and the adjacent water is open. cl: scene classes per cell (1 land, 2 water, 3 snow, NA).
shore_splash <- function(cl, shore, nr, nc, max_ctx_snow) {
  clr <- !is.na(cl)
  ctx_n <- box_sum(clr & shore$context, nr, nc, shore$ctx_px)
  ctx_s <- box_sum(clr & shore$context & cl %in% 3, nr, nc, shore$ctx_px)
  w_n <- box_sum(clr & shore$water, nr, nc, shore$wat_px)
  w_open <- box_sum(clr & shore$water & cl %in% 2, nr, nc, shore$wat_px)
  shore$is_shore & ctx_n >= 5 & ctx_s < max_ctx_snow * ctx_n & (w_n == 0 | w_open > 0.5 * w_n)
}

# Sum of a logical/numeric cell vector (row-major, as terra::values) over a (2k+1) x (2k+1) window
box_sum <- function(x, nr, nc, k) {
  m <- matrix(as.numeric(x), nr, nc, byrow = TRUE)
  cs <- function(a) { # along columns of a: window sums of half-width k
    z <- rbind(0, apply(a, 2, cumsum)); n <- nrow(a)
    hi <- pmin(seq_len(n) + k, n) + 1L; lo <- pmax(seq_len(n) - k, 1L)
    z[hi, , drop = FALSE] - z[lo, , drop = FALSE]
  }
  as.vector(cs(t(cs(m))))   # nc x nr, so column-major order is the row-major order of the raster
}
