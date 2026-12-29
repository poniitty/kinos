#' The geolocation of every scene
#'
#' Some Landsat scenes are not where they should be. **snowman finds and corrects them** before the
#' classification (`snowman::locate_landsat()`, version 0.3.0 or later), and by default this function only
#' takes its result over from the scene table: displaced scenes are in place already, old Tier 2 scenes whose place
#' cannot be found have been set aside, and every scene of the table is used, unshifted. This takes no time and needs
#' no images. Scenes that were added since snowman's check are used too, with a warning: run `locate_landsat()` again.
#' `prepare_observations()` does the same by itself, and [run_kinos()] reads the observations again when snowman
#' has corrected scenes since.
#'
#' **kinos' own check** is described in the rest of this section. It is used where the scene table does not have
#' snowman's result (sites made with snowman 0.2.1 or earlier), or with `source = "images"`. It finds scenes that are
#' clearly not in place and registers scenes that are a few
#' pixels off. The snow classifications cannot show this (the snowman classifiers also use fixed
#' predictors of the place, so a scene of another place still gets a plausible snow map): the check
#' uses the images themselves. It is built to keep every scene that is not clearly wrong: Tier 2 is
#' common in the high Arctic and on snowy scenes (few ground control points, low sun), and most such
#' scenes are in place.
#'
#' Each scene is compared with a reference: the mean of Tier 1 scenes of other years within a few days
#' of the same day of the year. Three image patterns ("fingerprints") are compared, each only where it
#' carries information:
#' * NDVI of clear, snow-free pixels (summer),
#' * NDSI of clear pixels (snow patterns during melt and in autumn),
#' * near-infrared reflectance of clear pixels (terrain, water and coast, also in snow-covered scenes).
#'
#' A fingerprint counts when the scene has at least `min_px` clear sampled pixels, its reference varies
#' (`min_ref_sd`) and the reference is consistent between odd and even years (`min_rel`); fingerprints
#' are combined with weights (consistency squared). The scene is then correlated with its reference at
#' zero shift (`r0`) and over shifts of up to `max_search_px` pixels in every direction (a coarse grid,
#' every shift within `max_shift` of zero, and a refinement around the best).
#'
#' Decisions, from the best match within `max_shift` pixels of zero ("near") and the best farther away
#' ("far"):
#' * in place: the near match beats the far one by at least `min_distinct`. If the best near shift is
#'   not zero and raises the correlation by at least `min_gain`, it is registered (`shift_x`, `shift_y`:
#'   columns east, rows south; kinos then reads the scene's observations from the shifted pixels);
#' * displaced: the far match beats the near one by at least `min_distinct_far`, is itself a good match
#'   (`min_match`, about what Tier 1 scenes reach) and is not at the edge of the search: the whole scene
#'   is several pixels off (common in Tier 2 TM scenes), and the shift is registered;
#' * no clear match (a flat correlation surface): the scene fails only if it also matches its own
#'   place poorly (`r0 < min_r0`) over a large clear area (at least `min_clear` of the sampled
#'   pixels): it shows another place or is garbled. Otherwise it is kept as it is (smooth, snowy
#'   landscapes give flat surfaces, and in mostly cloudy scenes the few clear pixels say little);
#' * no informative fingerprint (cloudy, little overlap, a reference that varies between years): the
#'   scene is kept, whatever its tier.
#' References are first built from all Tier 1 scenes, then rebuilt from the Tier 1 scenes that passed
#' unshifted.
#'
#' **Terrain shading** (`terrain = TRUE`, needs the site's DEM: `predictors/COPDEM.tif`, or
#' `ALOSDEM.tif` of earlier snowman versions). An independent reference that does not depend on other
#' images: the cosine of the solar incidence angle on the DEM at the scene's sun position (from its
#' acquisition time). Under snow and at low sun the brightness of a scene follows it closely (green
#' band where the clear part is mostly snow, near infrared otherwise; both high-pass filtered), which is
#' where the fingerprints are weakest (snow patterns differ between years). It is searched up to
#' `max_far_km` (Tier 2 TM scenes can be 1-2 km off, far beyond `max_search_px`). A terrain peak counts
#' when it is `terrain_z` robust standard deviations above the rest of the correlation surface, reaches
#' `terrain_min_r` and is not at the edge of the search. Then:
#' * a peak farther than `max_shift`, for the sensors in `far_sensors` (Landsat 4-5 TM: in the tests,
#'   clouds and valley fog in Landsat 8 scenes gave false far peaks, while all real km-scale
#'   displacements were TM scenes): the scene is displaced when the fingerprints, searched around the
#'   terrain offset, match there (`far_match`; their best shift is used) or the terrain peak is very
#'   strong (`far_z`; the terrain offset is used). Without that confirmation the place of the scene is
#'   unknown and it fails ("displaced, place unconfirmed"). A scene the fingerprints place clearly in
#'   place (`min_match`) stays in place;
#' * a peak within `max_shift`: the scene is in place and kept even when the fingerprints are flat;
#'   its near shift is taken from the fingerprints, or from the terrain when they are untested.
#' Without a terrain peak (high sun on snow-free ground, clouds) the fingerprint decisions above apply.
#' The column `evidence` says which test decided.
#'
#' kinos' own check needs the raw images (`imagery/*GMT.tif`) next to the classifications: run it before the images
#' are deleted. Sentinel-2 scenes are not checked (their geolocation is accurate).
#'
#' @param ls A landscape from [kinos_landscape()].
#' @param min_r0 A scene whose best match is far from zero fails when its correlation at zero shift is
#'   below this.
#' @param max_shift Shifts up to this many pixels count as "near" zero.
#' @param min_distinct,min_distinct_far How much the near (far) match must beat the other.
#' @param min_match Smallest correlation of a far match that registers a displaced scene.
#' @param min_clear Smallest clear share of the sampled pixels for a scene to fail.
#' @param max_search_px Largest shift (pixels) searched.
#' @param ref_days Half-width (days) of the reference window per fingerprint.
#' @param min_px,min_ref_sd,min_rel When a fingerprint counts (see Details).
#' @param min_gain Correlation gain needed to register a shift.
#' @param sample_step Every `sample_step`th pixel in rows and columns is compared.
#' @param terrain Use the terrain-shading match (see Details).
#' @param max_far_km Largest shift (km) searched by the terrain match.
#' @param terrain_z,terrain_min_r When a terrain peak counts (see Details).
#' @param far_sensors Sensors (file name prefixes) whose scenes may be registered beyond `max_search_px`.
#' @param far_match,far_z Confirmation of a displacement found by the terrain (see Details).
#' @param workers Parallel R processes (default: `threads` of the settings).
#' @param redo Repeat kinos' own check although the landscape has a finished one (`geolocation.csv`). By default
#'   the earlier result is kept and the check is skipped, so a rerun of a workflow script does not read
#'   all the images again (and still works after the images are deleted). Use `redo = TRUE` after new
#'   scenes, a reclassification or a change of the arguments. snowman's result is always taken over as it is now.
#' @param source `"auto"`: snowman's result where the scene table has it, otherwise kinos' own check;
#'   `"images"`: kinos' own check, whose result is then kept.
#' @return The landscape, invisibly; the result is in `geolocation.csv` in its folder (read it with
#'   [read_geolocation()]).
#' @export
check_geolocation <- function(ls, min_r0 = 0.3, max_shift = 3, max_search_px = 12, min_distinct = 0.02,
                              min_distinct_far = 0.05, min_match = 0.6, min_clear = 0.4,
                              ref_days = c(ndvi = 20, ndsi = 10, nir = 15), min_px = 1000,
                              min_ref_sd = c(ndvi = 0.05, ndsi = 0.05, nir = 0.02), min_rel = 0.5,
                              min_gain = 0.02, sample_step = 2, terrain = TRUE, max_far_km = 2.1,
                              terrain_z = 8, terrain_min_r = 0.15, far_sensors = c("LT04", "LT05"),
                              far_match = 0.5, far_z = 20, workers = NULL, redo = FALSE,
                              source = c("auto", "images")) {
  check_landscape(ls)
  source <- match.arg(source)
  if (source == "auto" && (redo || !identical(ls$steps$geolocation$source, "images"))) {
    sm <- snowman_geolocation(ls)
    if (!is.null(sm)) return(invisible(take_snowman_geolocation(ls, sm)))
    if (ls$sensor == "landsat" && is.null(ls$steps$geolocation))
      msg(paste("%s: the scene table has no geolocation check of snowman 0.3.0 or later (snowman::locate_landsat()):",
                "kinos checks the images itself"), ls$site_name)
  }
  if (!redo && !is.null(ls$steps$geolocation) && file.exists(lpath(ls, "geolocation.csv"))) {
    g <- read_geolocation(ls)
    msg("%s: geolocation already checked (%s; %d scenes, %d left out): kept. redo = TRUE checks again",
        ls$site_name, format(ls$steps$geolocation$time, "%Y-%m-%d %H:%M"), nrow(g), sum(!g$ok))
    return(invisible(ls))
  }
  sc <- read_csv_any(ls$scene_table)
  sc$date <- as.Date(sc$date)
  cls_dir <- file.path(ls$site_dir, "classifications")
  sc <- sc[file.exists(file.path(cls_dir, sc$file)), , drop = FALSE]
  sc <- sc[order(sc$date), , drop = FALSE]
  out_file <- lpath(ls, "geolocation.csv")
  if (ls$sensor != "landsat") {
    res <- data.frame(file = sc$file, date = sc$date, ok = TRUE, reason = "Sentinel-2: not checked",
                      shift_x = 0L, shift_y = 0L)
    utils::write.csv(res, out_file, row.names = FALSE)
    return(invisible(mark_done(ls, "geolocation")))
  }
  img <- file.path(ls$site_dir, "imagery", sc$file)
  if (!all(file.exists(img))) {
    stop(sum(!file.exists(img)), " of ", length(img), " images are missing from ", dirname(img[1]),
         ": the geolocation check needs the raw images (run it before deleting them)", call. = FALSE)
  }
  workers <- workers %||% ls$settings$threads
  tier <- if ("tier" %in% names(sc)) sc$tier else ifelse(grepl("_T2_", sc$file), "T2", "T1")
  sat <- if ("satid" %in% names(sc)) sc$satid else substr(sc$file, 1, 4)
  doy <- as.integer(format(sc$date, "%j")); year <- as.integer(format(sc$date, "%Y"))
  fp <- c("ndvi", "ndsi", "nir")

  # sampled pixels: a lattice inside a margin that every searched shift stays within
  tmpl <- terra::rast(file.path(cls_dir, sc$file[1]))
  nr <- terra::nrow(tmpl); nc <- terra::ncol(tmpl)
  M <- max_search_px + 2
  if (nr <= 2 * M + 10 || nc <= 2 * M + 10) stop("The landscape is too small for max_search_px = ", max_search_px)
  base <- as.vector(outer(seq(M + 1, nc - M, by = sample_step), (seq(M + 1, nr - M, by = sample_step) - 1) * nc, "+"))
  jobs <- lapply(seq_len(nrow(sc)), function(k) list(img = img[k], cls = file.path(cls_dir, sc$file[k]),
                                                     oli = sat[k] %in% c("LC08", "LC09")))
  msg("%s: reading %d scenes for the geolocation check", ls$site_name, nrow(sc))
  vals <- run_parallel(jobs, geo_read_scene, workers, cells = base)
  Fm <- lapply(stats::setNames(fp, fp), function(f) vapply(vals, function(v) v[[f]], integer(length(base))))
  snow_free <- vapply(vals, `[[`, numeric(1), "snow_free")
  clear_share <- colMeans(!is.na(Fm$nir))
  rm(vals)

  # ---- terrain shading: an independent reference (the DEM), searched far
  res_m <- terra::res(tmpl)[1]
  Mf <- min(round(max_far_km * 1000 / res_m), floor(min(nr, nc) / 3))
  dem_file <- site_dem(ls$site_dir)
  SH <- NULL
  if (isTRUE(terrain) && !is.null(dem_file) && Mf > max_shift) {
    cen <- terra::project(terra::vect(matrix(c(mean(as.vector(terra::ext(tmpl))[1:2]), mean(as.vector(terra::ext(tmpl))[3:4])), 1),
                                      crs = terra::crs(tmpl)), "EPSG:4326")
    ll <- terra::crds(cen)[1, ]
    sp <- sun_position(landsat_time(sc$file), ll[[1]], ll[[2]])
    sjobs <- lapply(seq_len(nrow(sc)), function(k) c(jobs[[k]], list(sun_elev = sp$elev[k], sun_az = sp$az[k])))
    msg("%s: terrain-shading match of %d scenes (%s; shifts up to %d px = %.1f km)", ls$site_name, nrow(sc),
        basename(dem_file), Mf, Mf * res_m / 1000)
    SH <- run_parallel(sjobs, geo_shade_scene, workers, dem_file = dem_file, max_far = Mf, max_shift = max_shift)
    gs <- function(name) vapply(SH, function(t) if (is.null(t[[name]])) NA_real_ else as.numeric(t[[name]]), numeric(1))
    SH <- data.frame(sh_r0 = gs("sh_r0"), sh_near = gs("sh_near"), sh_ndx = gs("sh_ndx"), sh_ndy = gs("sh_ndy"),
                     sh_best = gs("sh_best"), sh_dx = gs("sh_dx"), sh_dy = gs("sh_dy"), sh_z = gs("sh_z"),
                     sh_band = vapply(SH, `[[`, "", "sh_band"), sun_elev = gs("sun_elev"))
    SH$sig <- !is.na(SH$sh_z) & SH$sh_z >= terrain_z & SH$sh_best >= terrain_min_r &
      pmax(abs(SH$sh_dx), abs(SH$sh_dy)) < Mf - 1
    SH$far <- SH$sig & pmax(abs(SH$sh_dx), abs(SH$sh_dy)) > max_shift
  } else if (isTRUE(terrain)) {
    msg("%s: no DEM (predictors/COPDEM.tif or ALOSDEM.tif): fingerprints only", ls$site_name)
  }

  cc <- function(a, b) {
    ok <- !is.na(a) & !is.na(b)
    if (sum(ok) < 50) return(NA_real_)
    a <- a[ok]; b <- b[ok]
    if (stats::sd(a) < 1e-6 || stats::sd(b) < 1e-6) return(NA_real_)
    stats::cor(a, b)
  }
  # reference of scene k for fingerprint f (NULL when not informative) and its weight
  reference <- function(f, k, refs) {
    js <- which(year != year[k] & abs(doy - doy[k]) <= ref_days[[f]] & refs)
    if (length(js) < 3) return(NULL)
    Rm <- Fm[[f]][, js, drop = FALSE] / 1000
    R <- rowMeans(Rm, na.rm = TRUE); R[is.nan(R)] <- NA
    odd <- year[js] %% 2 == 1
    rel <- if (any(odd) && any(!odd)) cc(rowMeans(Rm[, odd, drop = FALSE], na.rm = TRUE),
                                         rowMeans(Rm[, !odd, drop = FALSE], na.rm = TRUE)) else NA
    n <- sum(!is.na(Fm[[f]][, k]) & !is.na(R))
    if (n < min_px || !is.finite(rel) || rel < min_rel || stats::sd(R, na.rm = TRUE) < min_ref_sd[[f]]) return(NULL)
    list(R = R, w = rel^2)
  }
  near <- expand.grid(dx = -max_shift:max_shift, dy = -max_shift:max_shift)
  coarse <- expand.grid(dx = seq(-max_search_px, max_search_px, by = 3), dy = seq(-max_search_px, max_search_px, by = 3))
  shifts <- unique(rbind(near, coarse))
  run_tests <- function(which_k, refs) {
    sj <- lapply(which_k, function(k) {
      rf <- Filter(Negate(is.null), lapply(stats::setNames(fp, fp), function(f) reference(f, k, refs)))
      ce <- if (!is.null(SH) && SH$far[k]) c(SH$sh_dx[k], SH$sh_dy[k]) else NULL
      c(jobs[[k]], list(refs = rf, centre = ce))
    })
    todo <- vapply(sj, function(j) length(j$refs) > 0, logical(1))
    out <- vector("list", length(which_k))
    out[todo] <- run_parallel(sj[todo], geo_shift_scene, workers, base = base, nc = nc, shifts = shifts,
                              max_search = max_search_px, max_shift = max_shift)
    out
  }
  decide <- function(T, idx) {
    tested <- !vapply(T, is.null, logical(1))
    g <- function(name) vapply(T, function(t) if (is.null(t) || is.null(t[[name]])) NA_real_ else as.numeric(t[[name]]), numeric(1))
    r0 <- g("r0"); rn <- g("rnear"); rf <- g("rfar")
    rf0 <- ifelse(is.na(rf), -Inf, rf)
    edge <- pmax(abs(g("fdx")), abs(g("fdy"))) >= max_search_px
    displaced <- tested & is.finite(rf0) & rf0 - rn >= min_distinct_far & rf0 >= min_match & !edge
    in_place <- tested & !displaced & rn - rf0 >= min_distinct
    flat <- tested & !displaced & !in_place
    ok <- !(flat & r0 < min_r0 & clear_share[idx] >= min_clear)
    dx <- ifelse(displaced, g("fdx"), g("ndx")); dy <- ifelse(displaced, g("fdy"), g("ndy"))
    rbest <- ifelse(displaced, rf, rn)
    reg <- (displaced | in_place) & (dx != 0 | dy != 0) & (rbest - r0) >= min_gain
    reg[is.na(reg)] <- FALSE
    how <- ifelse(displaced, "fingerprint, displaced", ifelse(in_place | flat, "fingerprint", ""))
    if (!is.null(SH)) {
      S <- SH[idx, ]
      strong_place <- tested & in_place & rn >= min_match           # the fingerprint clearly in place
      # terrain: displaced beyond the fingerprint search (only sensors whose scenes can be that far
      # off: in the tests, clouds and valley fog in Landsat 8 scenes gave false far peaks), or
      # confirming the place
      t_far <- S$far & !strong_place & sat[idx] %in% far_sensors
      t_near <- S$sig & !S$far
      # displaced: confirmed by the fingerprints around the terrain offset (they compare the same season
      # and are sharper: their best shift there is used) or by a very strong terrain peak; a far terrain
      # peak without that confirmation leaves the place of the scene unknown, and it fails
      rc <- g("rc")
      use_fp <- t_far & is.finite(rc) & rc >= far_match
      conf <- use_fp | (t_far & S$sh_z >= far_z)
      unconf <- t_far & !conf
      t_far <- t_far & conf
      dx[t_far] <- ifelse(use_fp, g("cdx"), S$sh_dx)[t_far]; dy[t_far] <- ifelse(use_fp, g("cdy"), S$sh_dy)[t_far]
      rbest[t_far] <- ifelse(use_fp, rc, S$sh_best)[t_far]
      reg[t_far] <- TRUE; ok[t_far] <- TRUE; displaced[t_far] <- TRUE; flat[t_far] <- FALSE
      how[t_far] <- ifelse(use_fp[t_far], "terrain + fingerprint, displaced", "terrain, displaced")
      ok[unconf] <- FALSE; reg[unconf] <- FALSE; displaced[unconf] <- FALSE; flat[unconf] <- FALSE
      how[unconf] <- "terrain, displaced but unconfirmed"
      # in place by the terrain: kept; with no fingerprint result the terrain's near shift is used
      ok[t_near] <- TRUE
      no_fp <- t_near & !(displaced | in_place)
      dx[no_fp] <- S$sh_ndx[no_fp]; dy[no_fp] <- S$sh_ndy[no_fp]; rbest[no_fp] <- S$sh_near[no_fp]
      reg[no_fp] <- (dx[no_fp] != 0 | dy[no_fp] != 0) & (S$sh_near[no_fp] - S$sh_r0[no_fp]) >= min_gain
      how[t_near] <- ifelse(no_fp[t_near], "terrain", paste0(how[t_near], " + terrain"))
      flat[t_near] <- FALSE
      tested <- tested | (S$sig %in% TRUE)
      reg[is.na(reg)] <- FALSE
    }
    list(tested = tested, r0 = r0, rbest = rbest, dx = dx, dy = dy, ok = ok, reg = reg, flat = flat,
         displaced = displaced, how = how,
         r0f = t(vapply(T, function(t) if (is.null(t)) rep(NA_real_, 3) else t$r0_fp[fp], numeric(3))))
  }
  msg("%s: testing the scenes", ls$site_name)
  t1 <- which(tier == "T1")
  d1 <- decide(run_tests(t1, tier == "T1"), t1)
  refs <- tier == "T1"; refs[t1[!d1$ok | d1$reg]] <- FALSE      # failed or shifted scenes are no reference
  d <- decide(run_tests(seq_len(nrow(sc)), refs), seq_len(nrow(sc)))

  reason <- ifelse(!d$tested, "untested", ifelse(!d$ok & d$how == "terrain, displaced but unconfirmed",
                   "displaced, place unconfirmed", ifelse(!d$ok, "no match with its place",
                   ifelse(d$displaced & d$reg, "displaced, registered", ifelse(d$flat, "weak match, kept",
                   ifelse(d$reg, "registered", ""))))))
  res <- data.frame(file = sc$file, date = sc$date, sensor = sat, tier = tier,
                    r0 = round(d$r0, 3), r0_ndvi = round(d$r0f[, 1], 3), r0_ndsi = round(d$r0f[, 2], 3),
                    r0_nir = round(d$r0f[, 3], 3), rbest = round(d$rbest, 3), best_dx = d$dx, best_dy = d$dy,
                    snow_free = round(snow_free, 3), clear = round(clear_share, 3), ok = d$ok, reason = reason,
                    evidence = d$how, shift_x = ifelse(d$reg, d$dx, 0L), shift_y = ifelse(d$reg, d$dy, 0L))
  if (!is.null(SH)) {
    res$sun_elev <- round(SH$sun_elev, 1); res$terrain_band <- SH$sh_band
    res$terrain_r0 <- round(SH$sh_r0, 3); res$terrain_r <- round(SH$sh_best, 3)
    res$terrain_dx <- SH$sh_dx; res$terrain_dy <- SH$sh_dy; res$terrain_z <- round(SH$sh_z, 1)
  }
  utils::write.csv(res, out_file, row.names = FALSE)
  tb <- table(paste(res$sensor, res$tier), ifelse(!d$tested, "untested", ifelse(res$ok, "pass", "fail")))
  msg("%s: geolocation: %d of %d scenes fail (%d untested), %d registered (%d by more than %d px)", ls$site_name,
      sum(!res$ok), nrow(res), sum(!d$tested), sum(d$reg), sum(d$reg & pmax(abs(res$shift_x), abs(res$shift_y)) > max_search_px),
      max_search_px)
  if (isTRUE(getOption("kinos.verbose", TRUE))) print(tb)
  invisible(mark_done(ls, "geolocation", n_fail = sum(!res$ok), n_shift = sum(d$reg),
                      source = if (source == "images") "images" else "kinos"))
}

# The result of snowman's geolocation check (snowman::locate_landsat(), version 0.3.0 or later), in the form of
# geolocation.csv: one row per scene of the scene table. snowman has put displaced scenes in place before the
# classification and has set aside the old Tier 2 scenes without a place, so every scene is used, unshifted.
# NULL where the scene table does not have it.
snowman_geolocation <- function(ls) {
  if (ls$sensor != "landsat" || !file.exists(ls$scene_table)) return(NULL)
  sc <- read_csv_any(ls$scene_table)
  if (!all(c("geo_version", "geo_status") %in% names(sc))) return(NULL)
  version <- suppressWarnings(as.numeric(sc$geo_version))
  done <- !is.na(version) & version >= 2
  if (!any(done)) return(NULL)
  sc <- sc[order(as.Date(sc$date)), , drop = FALSE]; done <- done[order(as.Date(sc$date))]
  num <- function(v) { x <- if (is.null(sc[[v]])) NA else suppressWarnings(as.numeric(sc[[v]])); ifelse(is.na(x), 0, x) }
  status <- ifelse(done, sc$geo_status, "new")
  why <- c("in place" = "", relocated = "displaced, put in place by snowman", unverified = "place not verified, kept",
           "not checked" = "not checked (Tier 1 scene of Landsat 7-9)", new = "not checked yet")
  data.frame(file = sc$file, date = as.character(as.Date(sc$date)),
             sensor = if (is.null(sc$satid)) substr(sc$file, 1, 4) else sc$satid,
             tier = if (is.null(sc$tier)) ifelse(grepl("_T2_", sc$file), "T2", "T1") else sc$tier,
             r0 = NA_real_, ok = TRUE, reason = ifelse(status %in% names(why), why[status], status), evidence = "snowman",
             shift_x = 0L, shift_y = 0L, geo_dx = num("geo_dx"), geo_dy = num("geo_dy"),
             geo_terrain = as.character(sc$geo_terrain) %in% "TRUE", stringsAsFactors = FALSE)
}

# Writes snowman's result `sm` to geolocation.csv, only where it differs from what is there (run_kinos() reads the
# observations again when the file is newer than they are)
take_snowman_geolocation <- function(ls, sm) {
  f <- lpath(ls, "geolocation.csv")
  tmp <- tempfile(fileext = ".csv")
  on.exit(unlink(tmp))
  utils::write.csv(sm, tmp, row.names = FALSE)
  same <- file.exists(f) && identical(readLines(f), readLines(tmp))
  n_new <- sum(sm$reason == "not checked yet")
  if (n_new) warning(n_new, " scene(s) have been added since snowman checked the geolocation: run snowman::locate_landsat() ",
                     "again (they are used as they are)", call. = FALSE)
  if (same && identical(ls$steps$geolocation$source, "snowman")) return(ls)
  if (file.exists(f) && !identical(ls$steps$geolocation$source, "snowman"))
    msg("%s: snowman's geolocation check replaces the one that kinos made", ls$site_name)
  if (!same) file.copy(tmp, f, overwrite = TRUE)
  msg("%s: geolocation: %d scenes, checked by snowman (%d were displaced and are in place now, %d not verified)",
      ls$site_name, nrow(sm), sum(sm$reason == "displaced, put in place by snowman"), sum(sm$reason == "place not verified, kept"))
  mark_done(ls, "geolocation", source = "snowman", n_fail = 0L, n_shift = 0L)
}

# Has snowman corrected scenes since kinos read its observations? TRUE where it has set aside a scene that is in
# use, where kinos' own check had left out or shifted a scene that is now in place, or where the classification of
# a corrected scene is newer than the observations.
places_changed <- function(ls) {
  f <- lpath(ls, "scenes.rds")
  if (!file.exists(f) || identical(ls$steps$geolocation$source, "images")) return(FALSE)
  sm <- snowman_geolocation(ls)
  if (is.null(sm)) return(FALSE)
  sc <- readRDS(f)
  known <- sc$file %in% sm$file
  if (any(sc$keep %in% TRUE & !known)) return(TRUE)
  not_0 <- function(x) if (is.null(x)) rep(FALSE, nrow(sc)) else !is.na(x) & x != 0
  out <- if (is.null(sc$geo_ok)) rep(FALSE, nrow(sc)) else sc$geo_ok %in% FALSE
  if (any(known & (out | not_0(sc$shift_x) | not_0(sc$shift_y)))) return(TRUE)
  moved <- sm$file[(sm$geo_dx != 0 | sm$geo_dy != 0 | sm$geo_terrain) & sm$file %in% sc$file]
  any(file.mtime(file.path(ls$site_dir, "classifications", moved)) > file.mtime(f), na.rm = TRUE)
}

#' Read the geolocation check of a landscape
#'
#' @param ls A landscape after [check_geolocation()].
#' @return The table of `geolocation.csv`: one row per scene with `ok` (used), the reason, the check that decided
#'   (`evidence`) and the whole-pixel shift `shift_x`, `shift_y` that kinos applies; from kinos' own check also the
#'   combined and per-fingerprint peaks, from snowman's also the offset that snowman has corrected (`geo_dx`, `geo_dy`).
#' @export
read_geolocation <- function(ls) {
  f <- lpath(ls, "geolocation.csv")
  if (!file.exists(f)) stop("No geolocation check for ", ls$site_name, ": run check_geolocation() first")
  x <- read_csv_any(f); x$date <- as.Date(x$date); x
}

# Fingerprints of one scene at the sampled cells: NDVI (clear, snow-free), NDSI and NIR (clear),
# as integers x 1000, and the snow-free share of its clear pixels
geo_read_scene <- function(job, cells) {
  b <- if (job$oli) c(g = "SR_B3", r = "SR_B4", n = "SR_B5", s = "SR_B6") else
    c(g = "SR_B2", r = "SR_B3", n = "SR_B4", s = "SR_B5")
  im <- terra::rast(job$img)
  v <- terra::extract(im[[b]], cells) * 2.75e-5 - 0.2
  cl <- terra::extract(terra::rast(job$cls)[[c("snow", "cloud")]], cells)
  clear <- !is.na(cl$cloud) & cl$cloud < 20
  snowfree <- clear & !is.na(cl$snow) & cl$snow < 20
  ind <- function(a, z) { x <- (a - z) / (a + z); x[!is.finite(x) | abs(x) > 1] <- NA; x }
  to_int <- function(x, keep) { x[!keep] <- NA; as.integer(round(x * 1000)) }
  list(ndvi = to_int(ind(v[[b[["n"]]]], v[[b[["r"]]]]), snowfree),
       ndsi = to_int(ind(v[[b[["g"]]]], v[[b[["s"]]]]), clear),
       nir = to_int(pmin(pmax(v[[b[["n"]]]], -0.1), 1.5), clear & is.finite(v[[b[["n"]]]])),
       snow_free = if (any(clear)) mean(snowfree[clear]) else NA_real_)
}

# One scene against its references: combined correlation at zero shift and over shifts (content of
# cell c read at c + dy * nc + dx). Uses only base R and terra (runs on workers).
geo_shift_scene <- function(job, base, nc, shifts, max_search, max_shift) {
  b <- if (job$oli) c(g = "SR_B3", r = "SR_B4", n = "SR_B5", s = "SR_B6") else c(g = "SR_B2", r = "SR_B3", n = "SR_B4", s = "SR_B5")
  v <- terra::values(terra::rast(job$img)[[b]]) * 2.75e-5 - 0.2
  cl <- terra::values(terra::rast(job$cls)[[c("snow", "cloud")]])
  clear <- !is.na(cl[, "cloud"]) & cl[, "cloud"] < 20
  snowfree <- clear & !is.na(cl[, "snow"]) & cl[, "snow"] < 20
  ind <- function(a, z) { x <- (a - z) / (a + z); x[!is.finite(x) | abs(x) > 1] <- NA; x }
  X <- list(ndvi = ind(v[, b[["n"]]], v[, b[["r"]]]), ndsi = ind(v[, b[["g"]]], v[, b[["s"]]]),
            nir = pmin(pmax(v[, b[["n"]]], -0.1), 1.5))
  X$ndvi[!snowfree] <- NA; X$ndsi[!clear] <- NA; X$nir[!clear | !is.finite(X$nir)] <- NA
  X <- lapply(X, function(x) round(x, 3))
  cc <- function(a, r) {
    ok <- !is.na(a) & !is.na(r)
    if (sum(ok) < 50) return(NA_real_)
    a <- a[ok]; r <- r[ok]
    if (stats::sd(a) < 1e-6 || stats::sd(r) < 1e-6) return(NA_real_)
    stats::cor(a, r)
  }
  fps <- names(job$refs); w <- vapply(job$refs, `[[`, numeric(1), "w")
  comb <- function(dx, dy) {
    r <- vapply(fps, function(f) cc(X[[f]][base + dy * nc + dx], job$refs[[f]]$R), numeric(1))
    ok <- is.finite(r)
    c(if (any(ok)) sum(r[ok] * w[ok]) / sum(w[ok]) else NA_real_, r)
  }
  R0 <- comb(0, 0)
  if (is.na(R0[1])) return(NULL)
  rs <- mapply(function(dx, dy) comb(dx, dy)[1], shifts$dx, shifts$dy)
  is_near <- pmax(abs(shifts$dx), abs(shifts$dy)) <= max_shift
  jn <- which(is_near)[which.max(rs[is_near])]
  rf <- rs; rf[is_near] <- NA
  if (all(is.na(rf))) { fx <- NA_integer_; fy <- NA_integer_; rfar <- NA_real_ } else {
    jf <- which.max(rf); fx <- shifts$dx[jf]; fy <- shifts$dy[jf]; rfar <- rf[jf]
    fine <- expand.grid(dx = fx + -2:2, dy = fy + -2:2)
    fine <- fine[abs(fine$dx) <= max_search & abs(fine$dy) <= max_search & pmax(abs(fine$dx), abs(fine$dy)) > max_shift, ]
    rr <- mapply(function(dx, dy) comb(dx, dy)[1], fine$dx, fine$dy)
    if (any(is.finite(rr)) && max(rr, na.rm = TRUE) > rfar) { k <- which.max(rr); fx <- fine$dx[k]; fy <- fine$dy[k]; rfar <- rr[k] }
  }
  r0_fp <- stats::setNames(rep(NA_real_, 3), c("ndvi", "ndsi", "nir")); r0_fp[fps] <- R0[-1]
  # around the offset found by the terrain shading (may lie beyond max_search): every shift within 2
  # pixels, with cells moved outside the image left out
  rc <- NA_real_; cdx <- NA_integer_; cdy <- NA_integer_
  if (!is.null(job$centre)) {
    nr <- length(X$nir) %/% nc
    br <- (base - 1) %/% nc + 1; bc <- (base - 1) %% nc + 1
    comb_safe <- function(dx, dy) {
      rr <- br + dy; cc2 <- bc + dx
      idx <- ifelse(rr >= 1 & rr <= nr & cc2 >= 1 & cc2 <= nc, (rr - 1) * nc + cc2, NA)
      r <- vapply(fps, function(f) cc(X[[f]][idx], job$refs[[f]]$R), numeric(1))
      ok <- is.finite(r)
      if (any(ok)) sum(r[ok] * w[ok]) / sum(w[ok]) else NA_real_
    }
    cs <- expand.grid(dx = job$centre[1] + -2:2, dy = job$centre[2] + -2:2)
    rcs <- mapply(comb_safe, cs$dx, cs$dy)
    if (any(is.finite(rcs))) { k <- which.max(rcs); rc <- rcs[k]; cdx <- as.integer(cs$dx[k]); cdy <- as.integer(cs$dy[k]) }
  }
  list(r0 = R0[1], rnear = rs[jn], ndx = as.integer(shifts$dx[jn]), ndy = as.integer(shifts$dy[jn]),
       rfar = rfar, fdx = as.integer(fx), fdy = as.integer(fy), r0_fp = r0_fp, rc = rc, cdx = cdx, cdy = cdy)
}

# Terrain-shading match of one scene: its brightness (green where the clear part is mostly snow, near
# infrared otherwise; both high-pass filtered at 9 x 9 pixels) correlated with the cosine of the solar
# incidence angle on the DEM at the scene's sun position, for every shift up to `max_far` pixels at
# once (masked normalised cross-correlation with FFTs; clouds and image edges are left out of every
# shift's sums). The shading at cell (row, col) is compared with the content at (row + dy, col + dx): a
# peak at (dx, dy) means the content is dx columns east and dy rows south of its place, as for the
# fingerprints. Uses only base R and terra (runs on workers).
geo_shade_scene <- function(job, dem_file, max_far, max_shift, min_n = 1500) {
  b <- if (job$oli) c(g = "SR_B3", n = "SR_B5") else c(g = "SR_B2", n = "SR_B4")
  cl <- terra::rast(job$cls)[[c("snow", "cloud")]]
  im <- terra::rast(job$img)[[b]]
  dem <- terra::rast(dem_file)
  if (!terra::compareGeom(dem, cl, stopOnError = FALSE)) dem <- terra::resample(dem, cl, method = "bilinear")
  if (!terra::compareGeom(im, cl, stopOnError = FALSE)) im <- terra::resample(im, cl, method = "near")
  sl <- terra::terrain(dem, "slope", unit = "radians"); as <- terra::terrain(dem, "aspect", unit = "radians")
  z <- (90 - job$sun_elev) * pi / 180; az <- job$sun_az * pi / 180
  ci <- cos(z) * cos(sl) + sin(z) * sin(sl) * cos(az - as)
  hp <- function(r) r - terra::focal(r, w = 9, fun = "mean", na.rm = TRUE)
  nr <- terra::nrow(cl); nc <- terra::ncol(cl)
  cv <- terra::values(cl)
  clear <- !is.na(cv[, "cloud"]) & cv[, "cloud"] < 20
  snow_share <- if (any(clear)) mean(cv[clear, "snow"] >= 50, na.rm = TRUE) else NA_real_
  band <- if (!is.na(snow_share) && snow_share >= 0.5) "g" else "n"
  out <- list(sh_r0 = NA_real_, sh_near = NA_real_, sh_ndx = NA_integer_, sh_ndy = NA_integer_, sh_best = NA_real_,
              sh_dx = NA_integer_, sh_dy = NA_integer_, sh_z = NA_real_, sh_band = c(g = "green", n = "nir")[[band]],
              sun_elev = job$sun_elev, snow_share = snow_share)
  if (sum(clear) < min_n) return(out)
  x <- im[[b[[band]]]]
  xv <- terra::values(x, mat = FALSE); xv[!clear] <- NA; terra::values(x) <- xv
  mat <- function(r) matrix(terra::values(r, mat = FALSE), nr, nc, byrow = TRUE)
  X <- mat(hp(x)); C <- mat(hp(ci))
  # zero-padded FFT cross-correlation: xc(P, Q)[dy, dx] = sum over cells of P(r, c) * Q(r + dy, c + dx)
  P <- stats::nextn(nr + max_far + 1); Q <- stats::nextn(nc + max_far + 1)
  pad <- function(m) { o <- matrix(0, P, Q); o[seq_len(nr), seq_len(nc)] <- m; o }
  mx <- !is.na(X); mc <- !is.na(C); X[!mx] <- 0; C[!mc] <- 0
  F <- function(m) stats::fft(pad(m))
  fMC <- Conj(F(mc * 1)); fA <- Conj(F(C)); fA2 <- Conj(F(C^2))
  fMX <- F(mx * 1); fB <- F(X); fB2 <- F(X^2)
  xc <- function(fp, fq) Re(stats::fft(fp * fq, inverse = TRUE)) / (P * Q)
  n <- xc(fMC, fMX); Sc <- xc(fA, fMX); Sx <- xc(fMC, fB); Scc <- xc(fA2, fMX); Sxx <- xc(fMC, fB2); Sxc <- xc(fA, fB)
  lag <- -max_far:max_far
  iy <- (lag %% P) + 1; ix <- (lag %% Q) + 1
  sub <- function(m) m[iy, ix]
  n <- round(sub(n)); Sc <- sub(Sc); Sx <- sub(Sx)
  num <- sub(Sxc) - Sc * Sx / n
  den <- sqrt(pmax(sub(Scc) - Sc^2 / n, 0) * pmax(sub(Sxx) - Sx^2 / n, 0))
  R <- num / den
  R[n < min_n | !is.finite(R)] <- NA                       # rows: dy, columns: dx
  if (all(is.na(R))) return(out)
  k <- which(R == max(R, na.rm = TRUE), arr.ind = TRUE)[1, ]
  dy <- lag[k[1]]; dx <- lag[k[2]]
  DY <- matrix(lag, length(lag), length(lag)); DX <- t(DY)
  away <- pmax(abs(DX - dx), abs(DY - dy)) > 4 & !is.na(R)
  near <- pmax(abs(DX), abs(DY)) <= max_shift & !is.na(R)
  out$sh_r0 <- R[max_far + 1, max_far + 1]
  if (any(near)) {
    kn <- which(near)[which.max(R[near])]
    out$sh_near <- R[kn]; out$sh_ndx <- as.integer(DX[kn]); out$sh_ndy <- as.integer(DY[kn])
  }
  out$sh_best <- R[k[1], k[2]]; out$sh_dx <- as.integer(dx); out$sh_dy <- as.integer(dy)
  bg <- R[away]
  # (1.4826 on top of mad(), which holds it already: one unit is about 1.5 robust SDs; terrain_z and far_z
  # were set on this scale)
  out$sh_z <- (out$sh_best - stats::median(bg)) / max(1.4826 * stats::mad(bg), 1e-3)
  out
}

# Apply fun to every element of xs on `workers` separate R processes (sequentially for 1).
# `helpers`: kinos functions that fun calls; they are sent to the workers with it. The worker function
# and its helpers use only base R and terra: they are sent without the package namespace, so the
# workers need not load kinos (e.g. during development with devtools::load_all()). A kinos function
# called by fun but not listed fails in the workers only (an error per job, not in a sequential run).
run_parallel <- function(xs, fun, workers = 1, ..., helpers = character(0)) {
  workers <- max(1L, min(as.integer(workers), length(xs)))
  if (workers == 1) return(lapply(xs, fun, ...))
  ns <- environment(run_parallel)
  env <- new.env(parent = globalenv())
  for (h in helpers) { f <- get(h, envir = ns); environment(f) <- globalenv(); assign(h, f, envir = env) }
  environment(fun) <- globalenv()
  cl <- start_workers(workers)
  on.exit(parallel::stopCluster(cl), add = TRUE)
  parallel::clusterEvalQ(cl, { requireNamespace("terra", quietly = TRUE); NULL })
  if (length(helpers)) parallel::clusterExport(cl, helpers, envir = env)
  parallel::parLapplyLB(cl, xs, fun, ...)
}
