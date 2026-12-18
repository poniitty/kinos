#' Check the geolocation of every scene
#'
#' Finds Landsat scenes that are clearly not where they should be, and registers scenes that are a few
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
#' References are first built from all Tier 1 scenes, then rebuilt from the Tier 1 scenes that passed.
#'
#' Needs the raw images (`imagery/*GMT.tif`) next to the classifications: run it before the images are
#' deleted. Sentinel-2 scenes are not checked (their geolocation is accurate).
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
#' @param workers Parallel R processes (default: `threads` of the settings).
#' @return The landscape, invisibly; the result is in `geolocation.csv` in its folder (read it with
#'   [read_geolocation()]).
#' @export
check_geolocation <- function(ls, min_r0 = 0.3, max_shift = 3, max_search_px = 12, min_distinct = 0.02,
                              min_distinct_far = 0.05, min_match = 0.6, min_clear = 0.4,
                              ref_days = c(ndvi = 20, ndsi = 10, nir = 15), min_px = 1000,
                              min_ref_sd = c(ndvi = 0.05, ndsi = 0.05, nir = 0.02), min_rel = 0.5,
                              min_gain = 0.02, sample_step = 2, workers = NULL) {
  check_landscape(ls)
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
      c(jobs[[k]], list(refs = rf))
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
    list(tested = tested, r0 = r0, rbest = rbest, dx = dx, dy = dy, ok = ok, reg = reg, flat = flat,
         displaced = displaced, r0f = t(vapply(T, function(t) if (is.null(t)) rep(NA_real_, 3) else t$r0_fp[fp], numeric(3))))
  }
  msg("%s: testing the scenes", ls$site_name)
  t1 <- which(tier == "T1")
  d1 <- decide(run_tests(t1, tier == "T1"), t1)
  refs <- tier == "T1"; refs[t1[!d1$ok]] <- FALSE
  d <- decide(run_tests(seq_len(nrow(sc)), refs), seq_len(nrow(sc)))

  reason <- ifelse(!d$tested, "untested", ifelse(!d$ok, "no match with its place",
                   ifelse(d$displaced & d$reg, "displaced, registered", ifelse(d$flat, "weak match, kept",
                   ifelse(d$reg, "registered", "")))))
  res <- data.frame(file = sc$file, date = sc$date, sensor = sat, tier = tier,
                    r0 = round(d$r0, 3), r0_ndvi = round(d$r0f[, 1], 3), r0_ndsi = round(d$r0f[, 2], 3),
                    r0_nir = round(d$r0f[, 3], 3), rbest = round(d$rbest, 3), best_dx = d$dx, best_dy = d$dy,
                    snow_free = round(snow_free, 3), clear = round(clear_share, 3), ok = d$ok, reason = reason,
                    shift_x = ifelse(d$reg, d$dx, 0L), shift_y = ifelse(d$reg, d$dy, 0L))
  utils::write.csv(res, out_file, row.names = FALSE)
  tb <- table(paste(res$sensor, res$tier), ifelse(!d$tested, "untested", ifelse(res$ok, "pass", "fail")))
  msg("%s: geolocation: %d of %d scenes fail (%d untested), %d registered", ls$site_name,
      sum(!res$ok), nrow(res), sum(!d$tested), sum(d$reg))
  if (isTRUE(getOption("kinos.verbose", TRUE))) print(tb)
  invisible(mark_done(ls, "geolocation", n_fail = sum(!res$ok), n_shift = sum(d$reg)))
}

#' Read the geolocation check of a landscape
#'
#' @param ls A landscape after [check_geolocation()].
#' @return The table of `geolocation.csv`: one row per scene with its combined and per-fingerprint
#'   peaks, `ok`, the reason of a failure and the whole-pixel shift.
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
  list(r0 = R0[1], rnear = rs[jn], ndx = as.integer(shifts$dx[jn]), ndy = as.integer(shifts$dy[jn]),
       rfar = rfar, fdx = as.integer(fx), fdy = as.integer(fy), r0_fp = r0_fp)
}

# Apply fun to every element of xs on `workers` separate R processes (sequentially for 1)
run_parallel <- function(xs, fun, workers = 1, ...) {
  workers <- max(1L, min(as.integer(workers), length(xs)))
  if (workers == 1) return(lapply(xs, fun, ...))
  # the worker function uses only base R and terra: send it without the package namespace, so the
  # workers need not load kinos (e.g. during development with devtools::load_all())
  environment(fun) <- globalenv()
  old <- Sys.getenv(c("OMP_NUM_THREADS", "OMP_PROC_BIND"), unset = NA)
  Sys.setenv(OMP_NUM_THREADS = "1", OMP_PROC_BIND = "false")
  on.exit(for (k in names(old)) if (is.na(old[[k]])) Sys.unsetenv(k) else do.call(Sys.setenv, as.list(old[k])), add = TRUE)
  cl <- parallel::makeCluster(workers)
  on.exit(parallel::stopCluster(cl), add = TRUE)
  parallel::clusterEvalQ(cl, { requireNamespace("terra", quietly = TRUE); NULL })
  parallel::parLapplyLB(cl, xs, fun, ...)
}
