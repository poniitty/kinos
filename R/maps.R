#' Annual snow maps
#'
#' Maps the annual melt-out, onset and snow-day sum of the sampled pixels to every valid 30 m cell of
#' the landscape, with LightGBM models on the static predictors (elevation, slope, northness,
#' eastness, late-spring radiation index, topographic position at ~150 m and ~1 km, snowman snow-cover
#' duration, land cover, position).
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
#' @return The landscape, invisibly; `maps/<metric>_annual.tif` (one layer per hydrological year; melt-out
#'   and onset as day of the hydrological year, 367 = the snow survived; snow-day sum in days) and for
#'   the low-rank method `maps/lowrank_components.csv` (the year scores and explained variance).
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
  dir.create(lpath(ls, "maps"), showWarnings = FALSE)
  Xn <- mp$X[mp$cells, , drop = FALSE]
  comp <- list()
  for (v in mc$metrics) {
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
    f <- lpath(ls, "maps", paste0(v, "_annual.tif"))
    write_atomic(r, f, function(x, ff) terra::writeRaster(x, ff, datatype = "INT2S", overwrite = TRUE, filetype = "GTiff",
                                                          gdal = c("COMPRESS=DEFLATE", "PREDICTOR=2")))
    msg("%s: %d yearly maps %d-%d (%s)", v, length(yrs), min(yrs), max(yrs), method)
  }
  if (length(comp)) utils::write.csv(do.call(rbind, comp), lpath(ls, "maps", "lowrank_components.csv"), row.names = FALSE)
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
#' @return A data frame (also written to `maps/validation.csv`).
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
  dir.create(lpath(ls, "maps"), showWarnings = FALSE)
  utils::write.csv(res, lpath(ls, "maps", "validation.csv"), row.names = FALSE)
  res
}

# predictors on the snowman grid, at the sampled pixels and at the cells to map
map_predictors <- function(ls) {
  L <- landscape_layers(ls, buffer_px = ls$settings$maps$buffer_px)
  pixels <- read_pixels(ls)
  info <- ls$detected$info
  X <- as.matrix(L$V[, c("elev", "slope", "northness", "eastness", "rad_may", "tpi_s", "tpi_l", "scd", "esalc")])
  X <- cbind(X, x_rel = (L$V$x - info$extent[["xmin"]]) / 1000, y_rel = (L$V$y - info$extent[["ymin"]]) / 1000)
  for (v in c("tpi_s", "tpi_l", "rad_may")) X[is.na(X[, v]), v] <- 0
  valid <- L$valid & stats::complete.cases(X)
  Xp <- X[pixels$cell, , drop = FALSE]
  list(X = X, cells = which(valid), Xp = Xp, ok_px = stats::complete.cases(Xp), pixels = pixels, template = L$stack[[1]])
}
annual_matrix <- function(an, v, yrs, pix) {
  Y <- matrix(NA_real_, length(yrs), length(pix))
  Y[cbind(match(an$hyear, yrs), match(an$pix, pix))] <- if (v %in% c("sdd", "onset")) pmin(an[[v]], 367) else an[[v]]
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
