#' Annual snow maps
#'
#' Maps the annual melt-out, onset and snow-day sum of the sampled pixels to every valid 30 m cell of
#' the landscape, with LightGBM models on the static predictors (elevation, slope, northness,
#' eastness, late-spring radiation index, topographic position at ~150 m and ~1 km, snowman snow-cover
#' duration, land cover, position, and the distance to the sea or a large lake, log10(m + 30), capped
#' at `sea_max_km`). The sea is water (snowman land cover) in connected areas of at least
#' `sea_min_km2`, or reaching the raster edge; where the sea lies outside the raster, give it as
#' `sea_polygons` (a file or sf object, e.g. a coastline) in the `maps` settings.
#'
#' Methods:
#' * `"per_year"` (default): one model per year and metric, as in snowpix.
#' * `"lowrank"`: the pixels' annual values are decomposed into their mean and
#'   `n_components` principal patterns of year-to-year variation (singular value decomposition of the
#'   pixel x year anomalies). One model maps the mean, one model maps each pattern's pixel loadings;
#'   the map of a year is the mean map plus the patterns weighted by that year's scores. The year-to-
#'   year variation of every cell then comes from the reconstruction itself rather than from the noise
#'   of independent yearly models; it needs `n_components + 1` models per metric instead of one per
#'   year. On the Kilpisjarvi test landscape, 8 components were as accurate as the per-year models for
#'   left-out pixels (annual values, anomalies and trends); fewer components were less accurate.
#'
#' The annual series is by default the combined one of [read_annual()] (reconstruction where images
#' exist, offset-adjusted model before), so maps over the whole period have no step where the images
#' begin. Compare the methods with [validate_maps()].
#'
#' @param ls A landscape after [reconstruct_snow()].
#' @param method `"lowrank"` or `"per_year"`. Default: the setting `maps$method`.
#' @param n_components Number of patterns of the low-rank method. Default: the setting.
#' @param years Optional hydrological years to map (default: all).
#' @return The landscape, invisibly; `results/maps/<metric>_annual.tif` (one layer per hydrological year; melt-out
#'   and onset as day of the hydrological year, 367 = the snow survived; snow-day sum in days) and for
#'   the low-rank method `results/maps/lowrank_components.csv` (the year scores and explained variance).
#' @export
map_snow <- function(ls, method = NULL, n_components = NULL, years = NULL) {
  check_landscape(ls)
  if (!requireNamespace("lightgbm", quietly = TRUE)) stop("map_snow() needs the lightgbm package")
  mc <- ls$settings$maps
  method <- match.arg(method %||% mc$method, c("lowrank", "per_year"))
  K <- n_components %||% mc$n_components
  mp <- map_predictors(ls)
  an <- read_annual(ls, if (identical(mc$series, "raw")) "recon" else "combined")
  if (!is.null(years)) an <- an[an$hyear %in% years, ]
  yrs <- sort(unique(an$hyear))
  Xn <- mp$X[mp$cells, , drop = FALSE]
  comp <- list()
  yrs_all <- yrs
  for (v in mc$metrics) {
    # only the years with values (assess_reliability() may have left a metric or years out)
    yrs <- yrs_all[yrs_all %in% an$hyear[is.finite(an[[v]])]]
    if (!length(yrs)) { msg("%s: no maps (left out: results/diagnostics/reliability.csv)", v); next }
    Y <- annual_matrix(an, v, yrs, mp$pixels$pix)
    k <- mp$ok_px
    P <- if (method == "per_year") {
      vapply(seq_along(yrs), function(j) {
        kk <- k & !is.na(Y[j, ])
        if (sum(kk) < 50) return(rep(NA_real_, nrow(Xn)))
        stats::predict(map_model(mp$Xp[kk, , drop = FALSE], Y[j, kk], mc$n_rounds, ls$settings$threads), Xn)
      }, numeric(nrow(Xn)))
    } else {
      lr <- lowrank_fit(Y[, k, drop = FALSE], K)
      comp[[v]] <- data.frame(metric = v, hyear = yrs, lr$scores, explained = lr$explained)
      tg <- cbind(mean = lr$mean, lr$loadings)
      Pm <- vapply(seq_len(ncol(tg)), function(j) stats::predict(map_model(mp$Xp[k, , drop = FALSE], tg[, j], mc$n_rounds,
                                                                        ls$settings$threads), Xn), numeric(nrow(Xn)))
      Pm[, 1] + Pm[, -1, drop = FALSE] %*% t(lr$scores)
    }
    P <- clamp_metric(P, v)
    r <- terra::rast(mp$template, nlyrs = length(yrs)); names(r) <- yrs
    vals <- matrix(NA_integer_, terra::ncell(r), length(yrs)); vals[mp$cells, ] <- round(P)
    terra::values(r) <- vals
    f <- rpath(ls, "maps", paste0(v, "_annual.tif"))
    write_atomic(r, f, function(x, ff) terra::writeRaster(x, ff, datatype = "INT2S", overwrite = TRUE, filetype = "GTiff",
                                                          gdal = c("COMPRESS=DEFLATE", "PREDICTOR=2")))
    msg("%s: %d yearly maps %d-%d (%s)", v, length(yrs), min(yrs), max(yrs), method)
  }
  if (length(comp)) utils::write.csv(do.call(rbind, comp), rpath(ls, "maps", "lowrank_components.csv"), row.names = FALSE)
  invisible(mark_done(ls, "maps", method = method, n_components = if (method == "lowrank") K else NA))
}

#' Compare map methods by leaving out pixel clusters
#'
#' Fits the map models without one group of pixel clusters at a time and predicts the left-out pixels:
#' the per-year method and the low-rank method with each number of components. Reports, per metric,
#' the root mean square error of the annual values, of the year-to-year anomalies (annual value minus
#' the pixel's mean) and of the per-pixel trends (days per decade), against the pixels' own series.
#'
#' @param ls A landscape after [reconstruct_snow()].
#' @param n_components Numbers of components of the low-rank method to compare.
#' @param folds Number of groups of clusters left out in turn.
#' @param metrics Metrics to compare (default: the settings).
#' @return A data frame (also written to `results/maps/validation.csv`).
#' @export
validate_maps <- function(ls, n_components = c(2, 4, 6, 8), folds = 5, metrics = NULL) {
  check_landscape(ls)
  mc <- ls$settings$maps
  mp <- map_predictors(ls)
  an <- read_annual(ls, if (identical(mc$series, "raw")) "recon" else "combined")
  yrs <- sort(unique(an$hyear))
  grp <- (mp$pixels$cluster - 1L) %% folds + 1L
  out <- list()
  for (v in metrics %||% mc$metrics) {
    Y <- annual_matrix(an, v, yrs, mp$pixels$pix)
    preds <- c(list(per_year = Y * NA), stats::setNames(lapply(n_components, function(k) Y * NA), paste0("lowrank_", n_components)))
    for (g in seq_len(folds)) {
      tr <- mp$ok_px & grp != g; te <- which(grp == g & mp$ok_px)
      if (!length(te)) next
      Xte <- mp$Xp[te, , drop = FALSE]
      for (j in seq_along(yrs)) {
        kk <- tr & !is.na(Y[j, ])
        if (sum(kk) >= 50) preds$per_year[j, te] <- stats::predict(map_model(mp$Xp[kk, , drop = FALSE], Y[j, kk], mc$n_rounds, ls$settings$threads), Xte)
      }
      for (k in n_components) {
        lr <- lowrank_fit(Y[, tr, drop = FALSE], k)
        tg <- cbind(mean = lr$mean, lr$loadings)
        Pm <- vapply(seq_len(ncol(tg)), function(j) stats::predict(map_model(mp$Xp[tr, , drop = FALSE], tg[, j], mc$n_rounds,
                                                                          ls$settings$threads), Xte), numeric(length(te)))
        preds[[paste0("lowrank_", k)]][, te] <- t(Pm[, 1] + Pm[, -1, drop = FALSE] %*% t(lr$scores))
      }
    }
    obs_tr <- ols_trend(Y, yrs)$slope * 10
    anom <- function(M) M - matrix(colMeans(M, na.rm = TRUE), nrow(M), ncol(M), byrow = TRUE)
    rmse <- function(a, b) sqrt(mean((a - b)^2, na.rm = TRUE))
    for (nm in names(preds)) {
      P <- clamp_metric(preds[[nm]], v)
      out[[paste(v, nm)]] <- data.frame(metric = v, method = nm, rmse_annual = rmse(P, Y),
                                        rmse_anomaly = rmse(anom(P), anom(Y)),
                                        rmse_trend = rmse(ols_trend(P, yrs)$slope * 10, obs_tr),
                                        sd_trend_observed = stats::sd(obs_tr, na.rm = TRUE))
    }
    msg("%s: done", v)
  }
  res <- do.call(rbind, out); rownames(res) <- NULL
  utils::write.csv(res, rpath(ls, "maps", "validation.csv"), row.names = FALSE)
  res
}

# predictors on the snowman grid, at the sampled pixels and at the cells to map
map_predictors <- function(ls) {
  L <- landscape_layers(ls, buffer_px = ls$settings$maps$buffer_px)
  pixels <- read_pixels(ls)
  info <- ls$detected$info
  X <- as.matrix(L$V[, c("elev", "slope", "northness", "eastness", "rad_may", "tpi_s", "tpi_l", "scd", "esalc")])
  X <- cbind(X, x_rel = (L$V$x - info$extent[["xmin"]]) / 1000, y_rel = (L$V$y - info$extent[["ymin"]]) / 1000)
  mc <- utils::modifyList(kinos_defaults()$maps, ls$settings$maps)   # landscapes made before these settings existed
  ds <- sea_distance(L$stack$esalc, mc)
  if (!is.null(ds)) X <- cbind(X, log_dsea = log10(pmin(ds, 1000 * mc$sea_max_km) + 30))
  for (v in c("tpi_s", "tpi_l", "rad_may")) X[is.na(X[, v]), v] <- 0
  valid <- L$valid & stats::complete.cases(X)
  Xp <- X[pixels$cell, , drop = FALSE]
  list(X = X, cells = which(valid), Xp = Xp, ok_px = stats::complete.cases(Xp), pixels = pixels, template = L$stack[[1]])
}
# Distance (m) of every cell to the sea or a large lake: water (snowman esalc 8) in connected areas of at
# least sea_min_km2, or that reach the raster edge with at least a tenth of that, and optional
# polygons or lines (sea_polygons: file or sf, e.g. a coastline) that may lie outside the raster. NULL
# when there is no such water (the predictor is then left out).
sea_distance <- function(esalc, mc) {
  wat <- terra::values(esalc, mat = FALSE) %in% 8
  nr <- terra::nrow(esalc); nc <- terra::ncol(esalc)
  d <- NULL
  if (any(wat)) {
    pt <- terra::values(terra::patches(terra::rast(esalc, vals = ifelse(wat, 1, NA)), directions = 8), mat = FALSE)
    m <- matrix(pt, nr, nc, byrow = TRUE)
    edge <- unique(c(m[1, ], m[nr, ], m[, 1], m[, nc])); edge <- edge[!is.na(edge)]
    km2 <- table(pt) * prod(terra::res(esalc)) / 1e6
    ids <- as.numeric(names(km2))[km2 >= mc$sea_min_km2 | (as.numeric(names(km2)) %in% edge & km2 >= mc$sea_min_km2 / 10)]
    big <- !is.na(pt) & pt %in% ids
    if (any(big)) d <- terra::values(terra::distance(terra::rast(esalc, vals = ifelse(big, 1, NA))), mat = FALSE)
  }
  if (!is.null(mc$sea_polygons)) {
    g <- mc$sea_polygons
    if (is.character(g)) g <- sf::st_read(g, quiet = TRUE)
    if (inherits(g, "sf") || inherits(g, "sfc")) g <- terra::vect(sf::st_transform(g, sf::st_crs(terra::crs(esalc))))
    dv <- terra::values(terra::distance(terra::rast(esalc, vals = 0), g), mat = FALSE)
    d <- if (is.null(d)) dv else pmin(d, dv)
  }
  if (is.null(d)) msg("Maps: no sea or large lake (>= %g km2) in the raster; distance to the sea not used", mc$sea_min_km2)
  d
}

# the values of metric v as a matrix [years x pixels]; rows of `an` of other years or pixels are left aside (a metric can
# lack some of the years, see assess_reliability())
annual_matrix <- function(an, v, yrs, pix) {
  Y <- matrix(NA_real_, length(yrs), length(pix))
  i <- cbind(match(an$hyear, yrs), match(an$pix, pix))
  ok <- stats::complete.cases(i)
  x <- an[[v]][ok]
  Y[i[ok, , drop = FALSE]] <- if (v %in% c("sdd", "onset")) pmin(x, 367) else x
  Y
}
map_model <- function(X, y, n_rounds, threads) {
  params <- list(objective = "regression", learning_rate = 0.05, num_leaves = 15, min_data_in_leaf = 20,
                 feature_fraction = 0.9, bagging_fraction = 0.8, bagging_freq = 1, lambda_l2 = 1, verbose = -1,
                 num_threads = threads, seed = 1L)
  lightgbm::lgb.train(params, lightgbm::lgb.Dataset(X, label = y, categorical_feature = "esalc"), nrounds = n_rounds, verbose = -1)
}
# mean and K patterns of year-to-year variation of Y [years x pixels]
lowrank_fit <- function(Y, K) {
  mu <- colMeans(Y, na.rm = TRUE); mu[is.na(mu)] <- mean(Y, na.rm = TRUE)
  A <- Y - matrix(mu, nrow(Y), ncol(Y), byrow = TRUE)
  A[is.na(A)] <- 0
  K <- min(K, nrow(A) - 1, ncol(A) - 1)
  sv <- svd(A, nu = K, nv = K)
  scores <- sv$u[, seq_len(K), drop = FALSE]
  colnames(scores) <- paste0("pc", seq_len(K))
  loadings <- sv$v[, seq_len(K), drop = FALSE] %*% diag(sv$d[seq_len(K)], K)
  list(mean = mu, scores = scores, loadings = loadings, explained = sum(sv$d[seq_len(K)]^2) / sum(sv$d^2))
}
clamp_metric <- function(P, v) {
  if (v == "sdd") pmin(pmax(P, 1), 367) else if (v == "onset") pmin(pmax(P, 1), 366) else pmin(pmax(P, 0), 366)
}

#' Trend maps from the annual maps, masked by snow persistence
#'
#' Per 30 m cell of the annual maps of [map_snow()]: the share of years in which the snow survived the
#' summer, the persistence class (see [snow_trends()]), the share of years without a lasting snow
#' season, and the trends of melt-out, onset and snow-day sum (days per decade), each given only where
#' the persistence class allows it; melt-out and onset trends also only where a snow season formed in
#' every year (setting `trends$max_absent`).
#'
#' The survival share is mapped from the sampled pixels' own shares (combined series, same period) with
#' a LightGBM model on the static predictors, as the annual melt-out maps smooth the day-367 values of
#' surviving snow towards earlier dates and so under-represent survival. Melt-out trends of
#' occasionally persistent cells treat mapped melt-out of day 366 or later as censored (Tobit).
#'
#' @param ls A landscape after [map_snow()].
#' @param period `c(first, last)` hydrological years; default: all mapped years.
#' @param chunk Approximate number of cells read at a time.
#' @param sen Also the Theil-Sen slopes (median of the pairwise slopes between years; about 2 minutes
#'   per 450 000 cells and 76 years on one core).
#' @return The landscape, invisibly; `results/maps/trends_<first>_<last>.tif` with layers `persistence` (1
#'   seasonal, 2 occasional, 3 frequent, 4 perennial), `survive_share`, `absent_share` (mapped like the
#'   survival share), `sdd_trend`, `onset_trend`,
#'   `scd_trend` (least squares) and with `sen` `sdd_sen`, `onset_sen`, `scd_sen` (Theil-Sen), all in
#'   days per decade.
#' @export
map_trends <- function(ls, period = NULL, chunk = 50000L, sen = TRUE) {
  check_landscape(ls)
  r <- trend_raster(ls, period, chunk, sen)
  period <- attr(r, "period")
  fo <- rpath(ls, "maps", sprintf("trends_%d_%d.tif", period[1], period[2]))
  write_atomic(r, fo, function(x, ff) terra::writeRaster(x, ff, datatype = "FLT4S", overwrite = TRUE, filetype = "GTiff",
                                                         gdal = c("COMPRESS=DEFLATE", "PREDICTOR=3")))
  invisible(ls)
}

# the trend layers of map_trends() for one period (SpatRaster, attribute "period")
trend_raster <- function(ls, period = NULL, chunk = 50000L, sen = TRUE) {
  if (!requireNamespace("lightgbm", quietly = TRUE)) stop("map_trends() needs the lightgbm package")
  rel <- read_reliability(ls)
  if (!is.null(rel) && !all(rel$metrics$model_ok & rel$metrics$season_ok))
    stop("trend maps need melt-out, onset and snow days over the same years, and some are left out here ",
         "(results/diagnostics/reliability.csv); the pixel trends are in results/pixel_trends.csv")
  f <- function(v) rfile(ls, "maps", paste0(v, "_annual.tif"))
  if (!all(file.exists(f(c("sdd", "onset", "scd"))))) stop("run map_snow() first")
  R <- lapply(stats::setNames(c("sdd", "onset", "scd"), c("sdd", "onset", "scd")), function(v) terra::rast(f(v)))
  yrs <- as.integer(names(R$sdd))
  period <- period %||% range(yrs)
  keep <- which(yrs >= period[1] & yrs <= period[2])
  yrs <- yrs[keep]; R <- lapply(R, function(r) r[[keep]])
  thr <- ls$settings$trends$persistence %||% c(frequent = 0.2, perennial = 0.8)
  # survival share: mapped from the pixels' shares
  mc <- ls$settings$maps
  mp <- map_predictors(ls)
  an <- read_annual(ls, if (identical(mc$series, "raw")) "recon" else "combined")
  S_px <- annual_matrix(an[an$hyear %in% yrs, ], "sdd", yrs, mp$pixels$pix)
  C_px <- annual_matrix(an[an$hyear %in% yrs, ], "scd", yrs, mp$pixels$pix)
  # as in snow_trends(): a year without a lasting snow season is a year the snow did not survive
  share_px <- colSums(S_px >= 367 & !is.na(S_px)) / colSums(!is.na(C_px))
  k <- mp$ok_px & is.finite(share_px)
  share <- rep(NA_real_, terra::ncell(R$sdd))
  share[mp$cells] <- if (any(share_px[k] > 0)) {
    pmin(pmax(stats::predict(map_model(mp$Xp[k, , drop = FALSE], share_px[k], mc$n_rounds, ls$settings$threads),
                             mp$X[mp$cells, , drop = FALSE]), 0), 1)
  } else 0
  share[share < 0.5 / length(yrs)] <- 0                   # less than half a year: seasonal
  # years without a lasting snow season: mapped from the pixels' shares likewise (the annual maps
  # predict a melt-out and onset in every year)
  absent_px <- colSums(is.na(S_px) & !is.na(C_px)) / pmax(colSums(!is.na(C_px)), 1)
  absent <- rep(NA_real_, terra::ncell(R$sdd))
  ka <- mp$ok_px & is.finite(absent_px)
  absent[mp$cells] <- if (any(absent_px[ka] > 0)) {
    pmin(pmax(stats::predict(map_model(mp$Xp[ka, , drop = FALSE], absent_px[ka], mc$n_rounds, ls$settings$threads),
                             mp$X[mp$cells, , drop = FALSE]), 0), 1)
  } else 0
  absent[absent < 0.5 / length(yrs)] <- 0
  max_absent <- ls$settings$trends$max_absent %||% 0
  nc <- terra::ncell(R$sdd)
  cn <- c("persistence", "survive_share", "absent_share", "sdd_trend", "onset_trend", "scd_trend")
  if (sen) cn <- c(cn, "sdd_sen", "onset_sen", "scd_sen")
  out <- matrix(NA_real_, nc, length(cn), dimnames = list(NULL, cn))
  ncl <- terra::ncol(R$sdd); nrw <- terra::nrow(R$sdd)
  rows_per <- max(1L, floor(chunk / ncl))
  n_tobit <- 0L
  for (r0 in seq(1L, nrw, by = rows_per)) {
    nr <- min(rows_per, nrw - r0 + 1L)
    b <- (r0 - 1L) * ncl + seq_len(nr * ncl)
    rd <- function(v) terra::values(R[[v]], row = r0, nrows = nr, mat = TRUE)
    S <- t(rd("sdd"))
    has <- colSums(!is.na(S)) >= 8 & !is.na(share[b])
    if (!any(has)) next
    S <- S[, has, drop = FALSE]; cells <- b[has]; loc <- which(has)
    S[S >= 366] <- 367
    cls <- persistence_class(share[cells], thr)
    us <- trend_usable(cls)
    reg <- absent[cells] <= max_absent
    us$sdd <- us$sdd & reg; us$onset <- us$onset & reg
    tr_s <- ols_trend(S, yrs)$slope
    occ <- which(cls == "occasional" & colSums(S >= 367, na.rm = TRUE) > 0)
    if (length(occ)) { tr_s[occ] <- censored_trend(S[, occ, drop = FALSE], yrs, max_cens = 1)$slope; n_tobit <- n_tobit + length(occ) }
    O <- t(rd("onset")[loc, , drop = FALSE]); C <- t(rd("scd")[loc, , drop = FALSE])
    tr_o <- ols_trend(O, yrs)$slope
    tr_c <- ols_trend(C, yrs)$slope
    vals <- cbind(as.integer(cls), share[cells], absent[cells], ifelse(us$sdd, 10 * tr_s, NA), ifelse(us$onset, 10 * tr_o, NA),
                  ifelse(us$scd, 10 * tr_c, NA))
    if (sen) vals <- cbind(vals, ifelse(us$sdd, 10 * sen_trend(S, yrs)$slope, NA),
                           ifelse(us$onset, 10 * sen_trend(O, yrs)$slope, NA), ifelse(us$scd, 10 * sen_trend(C, yrs)$slope, NA))
    out[cells, ] <- vals
  }
  r <- terra::rast(R$sdd, nlyrs = ncol(out)); names(r) <- colnames(out)
  terra::values(r) <- out
  tab <- table(factor(out[, 1], 1:4, c("seasonal", "occasional", "frequent", "perennial")))
  msg("Trend maps %d-%d: %s cells (%s); %d censored melt-out fits; %.1f %% of the cells without snow in some years (no melt-out and onset trends there)",
      period[1], period[2], format(sum(tab), big.mark = ","),
      paste(sprintf("%s %.1f%%", names(tab), 100 * tab / max(sum(tab), 1)), collapse = ", "), n_tobit,
      100 * mean(out[, "absent_share"] > max_absent, na.rm = TRUE))
  attr(r, "period") <- period
  r
}
