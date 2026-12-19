#' Prepare the snow observations of the sampled pixels
#'
#' Reads the snowman classification of every scene at the sampled pixels. Scene quality control:
#' * scenes that fail [check_geolocation()] are left out, and its one-pixel shifts are applied
#'   (setting `use_geolocation`); if the check has not been run, a warning is given;
#' * scenes with more than `qc_max_na` missing data or a mean classification confidence below
#'   `qc_min_cert` are left out;
#' * partly snow-covered scenes whose snow map is negatively correlated with the snow-cover duration
#'   of the place are left out (unless their water map agrees with permanent water).
#'
#' Each kept scene gives, per clear pixel (class 1-3), a soft snow label and a weight:
#' `y = snow / (land + water + snow)`, `w = (land + water + snow) / 100` (the share not attributed to
#' cloud or artificial surfaces). Observations with `w < min_label_w` are dropped. With the setting
#' `geo_weight` (e.g. 0.6), the weight of a tested scene is also scaled by `min(1, r0 / geo_weight)`
#' (`r0`: its correlation with its reference in [check_geolocation()]), so scenes that match their
#' place poorly count less.
#'
#' @param ls A landscape after [sample_pixels()].
#' @param workers Parallel R processes (default: `threads` of the settings).
#' @return The landscape, invisibly; `obs.rds` (one row per pixel and scene) and `scenes.rds` (QC per
#'   scene) in its folder.
#' @export
prepare_observations <- function(ls, workers = NULL) {
  check_landscape(ls)
  so <- ls$settings$observations
  pixels <- read_pixels(ls)
  hs <- season_of(ls)$start
  sc <- read_csv_any(ls$scene_table); sc$date <- as.Date(sc$date)
  cls_dir <- file.path(ls$site_dir, "classifications")
  sc <- sc[file.exists(file.path(cls_dir, sc$file)), c("file", "date"), drop = FALSE]
  sc <- sc[order(sc$date), , drop = FALSE]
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
      msg("Geolocation: %d scene(s) left out, %d registered (shifted)", sum(!sc$geo_ok), sum(sc$shift_x != 0 | sc$shift_y != 0))
    } else warning("No geolocation check: misplaced scenes are kept. Run check_geolocation() first ",
                   "(it needs the raw images)", call. = FALSE)
  }

  sv <- terra::rast(ls$snow_vars)
  jobs <- lapply(seq_len(nrow(sc)), function(k) list(
    file = file.path(cls_dir, sc$file[k]), sx = sc$shift_x[k], sy = sc$shift_y[k], run = sc$geo_ok[k]))
  msg("%s: reading %d scenes at %d pixels", ls$site_name, nrow(sc), nrow(pixels))
  res <- run_parallel(jobs, obs_read_scene, workers %||% ls$settings$threads, sv_file = ls$snow_vars,
                      cells = pixels$cell, so = so[c("qc_max_na", "qc_min_cert", "min_label_w")])
  qc <- do.call(rbind, lapply(res, `[[`, "qc"))
  scenes <- cbind(sc, qc)
  scenes$keep <- scenes$keep & scenes$geo_ok
  scenes$reason <- ifelse(!scenes$geo_ok, "geolocation", scenes$reason)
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
  npp <- tabulate(obs$pix, nrow(pixels))
  msg("Scenes kept: %d of %d; observations: %d; per pixel median %.0f (range %d-%d); hydrological years %d-%d",
      sum(scenes$keep), nrow(scenes), nrow(obs), stats::median(npp), min(npp), max(npp),
      min(obs$hyear), max(obs$hyear))
  invisible(mark_done(ls, "observations", n_scenes = sum(scenes$keep), n_obs = nrow(obs)))
}

# One scene: quality control and the observations at the sampled cells (shifted where the scene is off)
obs_read_scene <- function(job, sv_file, cells, so) {
  empty <- data.frame(na_cvr = NA_real_, snow_cvr = NA_real_, avg_cert = NA_real_, cor_scd = NA_real_,
                      cor_wat = NA_real_, keep = FALSE, reason = "")
  if (!job$run) { empty$reason <- "geolocation"; return(list(qc = empty, obs = NULL)) }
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
                     cor_wat = cor_wat, keep = keep, reason = reason)
    if (!keep) return(list(qc = qc, obs = NULL))
    v <- V4[cells, , drop = FALSE]
    tot <- v[, "land"] + v[, "water"] + v[, "snow"]
    clear <- !is.na(v[, "class"]) & v[, "class"] %in% 1:3 & !is.na(tot) & tot > 0
    obs <- data.frame(pix = which(clear), y = v[clear, "snow"] / tot[clear], w = pmin(tot[clear] / 100, 1))
    list(qc = qc, obs = obs[obs$w >= so$min_label_w, ])
  }, error = function(e) { empty$reason <- paste("error:", conditionMessage(e)); list(qc = empty, obs = NULL) })
}
