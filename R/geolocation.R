#' Check the geolocation of every scene
#'
#' Finds Landsat scenes that are not where they should be. At Kilpisjarvi most Tier 2 TM scenes show
#' another place altogether, and some Tier 1 scenes are off too. Their snow classifications still look
#' plausible, because the snowman classifiers also use fixed predictors of the place (elevation, ESA
#' water, median images), so a check on the classifications alone is fooled: the check uses the
#' images themselves.
#'
#' Each scene is compared with a reference: the mean of Tier 1 scenes of other years within a few days
#' of the same day of the year. Three image patterns ("fingerprints") are compared, each only where it
#' carries information:
#' * NDVI of clear, snow-free pixels (summer),
#' * NDSI of clear pixels (snow patterns during melt and in autumn),
#' * near-infrared reflectance of clear pixels (terrain and lakes, also in snow-covered scenes).
#'
#' The test is the shape of the correlation around zero shift, as in ruska's geometry check: `peak` =
#' correlation at zero shift minus the best correlation with the scene moved `shift_px` pixels in any
#' of 8 directions. A well-placed scene correlates best at zero shift, even when its correlation is low
#' (melting snow, haze, low sun); a misplaced one does not. A fingerprint counts only when the scene has
#' at least `min_px` clear sampled pixels, its reference varies (`min_ref_sd`) and the reference is
#' consistent between odd and even years (`min_rel`); the fingerprints are averaged with weights
#' (consistency squared). References are rebuilt from the Tier 1 scenes that passed, and the scenes
#' tested again.
#'
#' A scene fails when its combined peak is below `min_peak` (by tier: Tier 1 scenes, which USGS has
#' already checked, fail only when clearly misplaced). A scene without an informative fingerprint
#' (cloudy, tiny overlap) is untested: it passes, except a Tier 2 scene with more than `max_snow_free`
#' of its clear pixels snow-free (where its position would matter). A passing scene whose fingerprints
#' agree on a one-pixel shift that raises the correlation by at least `min_gain` gets `shift_x`,
#' `shift_y` (columns east, rows south: the scene's content is that far off); kinos then reads its
#' observations from the shifted pixels.
#'
#' Needs the raw images (`imagery/*GMT.tif`) next to the classifications: run it before the images are
#' deleted. Sentinel-2 scenes are not checked (their geolocation is accurate).
#'
#' @param ls A landscape from [kinos_landscape()].
#' @param min_peak Smallest accepted combined peak for Tier 1 and Tier 2 scenes.
#' @param shift_px Shift (pixels) of the peak test.
#' @param ref_days Half-width (days) of the reference window per fingerprint.
#' @param min_px,min_ref_sd,min_rel When a fingerprint counts (see Details).
#' @param max_snow_free Untested Tier 2 scenes fail when more than this share of their clear pixels is
#'   snow-free.
#' @param min_gain Correlation gain needed to accept a one-pixel shift.
#' @param sample_step Every `sample_step`th pixel in rows and columns is tested.
#' @param workers Parallel R processes for reading the images (default: `threads` of the settings).
#' @return The landscape, invisibly; the result is in `geolocation.csv` in its folder (read it with
#'   [read_geolocation()]).
#' @export
check_geolocation <- function(ls, min_peak = c(T1 = 0, T2 = 0.04), shift_px = 4,
                              ref_days = c(ndvi = 20, ndsi = 10, nir = 15), min_px = 1000,
                              min_ref_sd = c(ndvi = 0.05, ndsi = 0.05, nir = 0.02), min_rel = 0.5,
                              max_snow_free = 0.05, min_gain = 0.02, sample_step = 2, workers = NULL) {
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
  tier <- if ("tier" %in% names(sc)) sc$tier else ifelse(grepl("_T2_", sc$file), "T2", "T1")
  sat <- if ("satid" %in% names(sc)) sc$satid else substr(sc$file, 1, 4)
  doy <- as.integer(format(sc$date, "%j")); year <- as.integer(format(sc$date, "%Y"))

  # pixels: a lattice inside a margin, plus every pixel that a shift moves a lattice pixel to
  tmpl <- terra::rast(file.path(cls_dir, sc$file[1]))
  nr <- terra::nrow(tmpl); nc <- terra::ncol(tmpl)
  M <- max(shift_px, 1)
  base <- as.vector(outer((seq(M + 1, nc - M, by = sample_step)), (seq(M + 1, nr - M, by = sample_step) - 1) * nc, "+"))
  dirs <- expand.grid(dx = -1:1, dy = -1:1); dirs <- dirs[dirs$dx != 0 | dirs$dy != 0, ]
  off_peak <- shift_px * (dirs$dy * nc + dirs$dx)
  sg <- expand.grid(dx = -1:1, dy = -1:1); off_s <- sg$dy * nc + sg$dx
  cells <- sort(unique(as.vector(outer(base, c(0, off_peak, off_s), "+"))))
  bi <- match(base, cells)
  shifted <- function(o) match(base + o, cells)

  # sampled fingerprints of every scene (integers: index x 1000; NA where not clear)
  msg("%s: reading %d scenes for the geolocation check", ls$site_name, nrow(sc))
  jobs <- lapply(seq_len(nrow(sc)), function(k) list(img = img[k], cls = file.path(cls_dir, sc$file[k]),
                                                     oli = sat[k] %in% c("LC08", "LC09")))
  vals <- run_parallel(jobs, geo_read_scene, workers %||% ls$settings$threads, cells = cells)
  fp <- c("ndvi", "ndsi", "nir")
  Fm <- lapply(stats::setNames(fp, fp), function(f) vapply(vals, function(v) v[[f]], integer(length(cells))))
  snow_free <- vapply(vals, `[[`, numeric(1), "snow_free")
  rm(vals)

  cc <- function(a, b) {
    ok <- is.finite(a) & is.finite(b)
    if (sum(ok) < 50) return(NA_real_)
    a <- a[ok]; b <- b[ok]
    if (stats::sd(a) < 1e-6 || stats::sd(b) < 1e-6) return(NA_real_)
    stats::cor(a, b)
  }
  test_scene <- function(f, k, refs) {
    js <- which(year != year[k] & abs(doy - doy[k]) <= ref_days[[f]] & refs)
    na <- c(n = NA, peak = NA, rel = NA, w = 0, dx = NA, dy = NA, gain = NA)
    if (length(js) < 3) return(na)
    Rm <- Fm[[f]][bi, js, drop = FALSE] / 1000
    R <- rowMeans(Rm, na.rm = TRUE)
    odd <- year[js] %% 2 == 1
    rel <- if (any(odd) && any(!odd)) cc(rowMeans(Rm[, odd, drop = FALSE], na.rm = TRUE),
                                         rowMeans(Rm[, !odd, drop = FALSE], na.rm = TRUE)) else NA
    x <- Fm[[f]][, k] / 1000
    n <- sum(is.finite(x[bi]) & is.finite(R))
    if (n < min_px || !is.finite(rel) || rel < min_rel || stats::sd(R, na.rm = TRUE) < min_ref_sd[[f]]) {
      na["n"] <- n; return(na)
    }
    r0 <- cc(x[bi], R)
    rs <- vapply(off_peak, function(o) cc(x[shifted(o)], R), numeric(1))
    cs <- vapply(off_s, function(o) cc(x[shifted(o)], R), numeric(1))
    if (!is.finite(r0) || !any(is.finite(rs))) { na["n"] <- n; return(na) }
    b <- which.max(cs)
    c(n = n, peak = r0 - max(rs, na.rm = TRUE), rel = rel, w = rel^2, dx = sg$dx[b], dy = sg$dy[b],
      gain = cs[b] - r0)
  }
  run_tests <- function(refs) lapply(stats::setNames(fp, fp), function(f)
    t(vapply(seq_len(nrow(sc)), function(k) test_scene(f, k, refs), numeric(7))))
  decide <- function(G) {
    W <- sapply(fp, function(f) G[[f]][, "w"]); W[is.na(W)] <- 0
    PK <- sapply(fp, function(f) G[[f]][, "peak"]); PK[W == 0] <- NA
    peak <- ifelse(rowSums(W) > 0, rowSums(ifelse(is.na(PK), 0, PK) * W) / rowSums(W), NA)
    thr <- ifelse(tier == "T2", min_peak[["T2"]], min_peak[["T1"]])
    ok <- ifelse(is.na(peak), !(tier == "T2" & !is.na(snow_free) & snow_free > max_snow_free), peak >= thr)
    list(peak = peak, ok = ok, PK = PK)
  }
  # pass 1 with all Tier 1 scenes as references, pass 2 with the Tier 1 scenes that passed
  msg("%s: testing the scenes", ls$site_name)
  G <- run_tests(tier == "T1")
  d <- decide(G)
  G <- run_tests(tier == "T1" & d$ok)
  d <- decide(G)

  # one-pixel shifts on which the informative fingerprints agree
  DX <- sapply(fp, function(f) G[[f]][, "dx"]); DY <- sapply(fp, function(f) G[[f]][, "dy"])
  GN <- sapply(fp, function(f) G[[f]][, "gain"])
  inf <- !is.na(d$PK)
  one <- function(M) apply(ifelse(inf, M, NA), 1, function(v) { v <- unique(v[!is.na(v)]); if (length(v) == 1) v else NA })
  sx <- one(DX); sy <- one(DY)
  mg <- apply(ifelse(inf, GN, NA), 1, function(v) if (all(is.na(v))) NA else min(v, na.rm = TRUE))
  move <- d$ok & !is.na(sx) & !is.na(sy) & (sx != 0 | sy != 0) & !is.na(mg) & mg >= min_gain
  reason <- ifelse(is.na(d$peak), ifelse(d$ok, "untested", "untested Tier 2, mostly snow-free"),
                   ifelse(d$ok, "", "no zero-shift peak"))
  res <- data.frame(file = sc$file, date = sc$date, sensor = sat, tier = tier,
                    peak = round(d$peak, 3), peak_ndvi = round(d$PK[, "ndvi"], 3), peak_ndsi = round(d$PK[, "ndsi"], 3),
                    peak_nir = round(d$PK[, "nir"], 3), snow_free = round(snow_free, 3), ok = d$ok, reason = reason,
                    shift_x = ifelse(move, sx, 0L), shift_y = ifelse(move, sy, 0L))
  utils::write.csv(res, out_file, row.names = FALSE)
  tb <- table(paste(res$sensor, res$tier), ifelse(res$ok, "pass", "fail"))
  msg("%s: geolocation: %d of %d scenes fail (%d untested), %d get a one-pixel shift", ls$site_name,
      sum(!res$ok), nrow(res), sum(is.na(res$peak)), sum(move))
  if (isTRUE(getOption("kinos.verbose", TRUE))) print(tb)
  invisible(mark_done(ls, "geolocation", n_fail = sum(!res$ok), n_shift = sum(move)))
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
