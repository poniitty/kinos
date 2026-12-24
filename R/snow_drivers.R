# Which terrain factors explain where snow lies longest and where it changed: GAMs of the sampled
# pixels' typical snow, trends and variability on terrain (as greening_drivers() of the sibling package
# ruska for greenness)

#' Which terrain factors explain the snow pattern and its change
#'
#' Generalised additive models of per-pixel snow metrics against the terrain of each pixel, fitted to
#' the **sampled pixels** with their image-anchored values (the `recon` series by default). The annual
#' maps are not used: they are predictions from the same terrain, so a model of them would mostly
#' rediscover the mapping model. The design follows `greening_drivers()` of the ruska package, so that
#' the outputs of the two packages compare directly.
#'
#' **Responses** (`response`), for melt-out (`sdd`), onset and snow-cover duration (`scd`), over the
#' series' years (the same period as [snow_trends()]):
#' * `"typical"`: the pixel's mean (and for `continuity` the mean snow continuity of
#'   [snow_continuity()]);
#' * `"trend"`: the least-squares trend (days per decade) of [snow_trends()];
#' * `"sen"`: its Theil-Sen trend;
#' * `"variability"`: the year-to-year standard deviation of the detrended series.
#' Melt-out and onset are used only where they are comparable (trend flag 0 or 2 of [snow_trends()]:
#' the snow forms and melts every year, or survives only occasionally), as their trends are.
#'
#' **Predictors** in priority order ([default_snow_predictors()]): elevation, slope, the late-spring
#' radiation index (the energy side of aspect; it replaces northness), eastness, topographic position at
#' about 1 km and 150 m, wind shelter (Winstral's Sx, weighted by the drift rose of the snow-season wind,
#' [terrain_predictors()], [wind_climate()]), the sky-view factor and the distance to the sea (log); for
#' trend-type responses also the pixel's typical value of the same metric over the same years (placed
#' right after elevation: do late snowbeds change more than ridges?). No land cover, treeline or
#' snowman snow variables: the snow pattern is the response here. Predictors that the ones before them
#' already describe are left out first ([screen_predictors()]), so that every effect can be estimated
#' from variation of its own.
#'
#' One model per response (mgcv::bam, REML): `y = intercept + s(x1) + ... + s(xp) [+ s(east, north)] + e`.
#' Trend-type responses are weighted by their precision, 1 / (SE^2 + tau^2), with tau^2 the spread of the
#' true values around the model (from the residuals), bounded to 0.2-5 times the median weight. Skill is
#' judged by spatial block cross-validation (square blocks of `block_m`), which unlike the in-sample R2 is
#' not inflated by neighbouring pixels. Reported: model fit (n, deviance explained, adjusted R2, block-CV
#' R2 with and without the optional location smooth and of the location smooth alone), importance
#' (deviance explained lost when the term is dropped, i.e. its unique contribution, and that of the term
#' alone), response shapes (partial effects with 95 % bands over the 2-98 % range of each predictor, a
#' word for the shape, and the raw pattern: weighted means of the response in bins of the predictor),
#' concurvity. Partial effects are conditional on the other predictors; where predictors overlap a
#' partial effect can differ from the raw pattern, even in sign. The bands and p values come from the
#' spatial blocks (a block jackknife), because neighbouring pixels are alike: with independent pixels
#' assumed, bands that should hold the true effect in 95 % of cases held it in 17-37 % in simulations
#' (residuals correlated over 120-480 m), with the blocks in 83-91 %. Where residual patterns are wider
#' than the blocks the bands are still too narrow: use a larger `block_m`.
#'
#' @param ls A landscape after [snow_trends()] (and [wind_climate()] for the weighted wind shelter).
#' @param response `"typical"`, `"trend"`, `"sen"` or `"variability"`.
#' @param metrics Snow metrics (`"sdd"`, `"onset"`, `"scd"`; for `"typical"` also `"continuity"`).
#' @param series `"recon"` (default: image-anchored values), `"combined"` or `"model"`.
#' @param predictors Predictor names in priority order (default [default_snow_predictors()]).
#' @param k Basis size of each smooth.
#' @param spatial Add the location smooth s(east, north).
#' @param k_spatial Its basis size (default: about one per 4 km2, 10-60).
#' @param block_m,folds Spatial block cross-validation.
#' @param importance Refit without each term and with each term alone.
#' @param screen,max_r2_pair,max_r2 Predictor screening ([screen_predictors()]).
#' @param plot Write the response shapes as PNG files to `results/drivers/figures/`.
#' @param seed Random seed.
#' @return A list (`fit`, `importance`, `shapes`, `screening`, `pixels`, `models`), invisibly; tables in
#'   `results/drivers/` (`snow_drivers_<response>_fit.csv`, `_importance.csv`, `_shapes.csv`,
#'   `_screening.csv`, and `snow_drivers_pixels.csv` with every pixel's predictors and responses).
#' @export
snow_drivers <- function(ls, response = c("typical", "trend", "sen", "variability"), metrics = NULL,
                         series = c("recon", "combined", "model"), predictors = NULL, k = 6, spatial = FALSE,
                         k_spatial = NULL, block_m = 1000, folds = 5, importance = TRUE, screen = TRUE,
                         max_r2_pair = 0.7, max_r2 = 0.9, plot = TRUE, seed = 1) {
  if (!requireNamespace("mgcv", quietly = TRUE)) stop("snow_drivers() needs the mgcv package", call. = FALSE)
  check_landscape(ls)
  response <- match.arg(response); series <- match.arg(series)
  px <- read_pixels(ls)
  metrics <- metrics %||% c("sdd", "onset", "scd", if (response == "typical") "continuity")
  P <- snow_predictor_table(ls, px)
  resp <- snow_responses(ls, px, response, metrics, series)
  if (is.null(k_spatial)) {
    e <- as.vector(terra::ext(terra::rast(ls$snow_vars)))
    k_spatial <- as.integer(min(60, max(10, round((e[2] - e[1]) * (e[4] - e[3]) / 4e6))))
  }
  predictors <- predictors %||% default_snow_predictors()
  predictors <- intersect(predictors, names(P))
  blocks <- paste(floor(px$x / block_m), floor(px$y / block_m))
  set.seed(seed)
  out_fit <- list(); out_imp <- list(); out_sh <- list(); out_scr <- list(); models <- list()
  for (rn in names(resp$values)) {
    y <- resp$values[[rn]]; se <- resp$se[[rn]]
    X <- P[, predictors, drop = FALSE]
    if (response != "typical" && !is.null(resp$typical[[rn]])) X$typical <- resp$typical[[rn]]
    ok <- is.finite(y)
    cont <- names(X)
    keep <- vapply(cont, function(v) {
      x <- X[[v]][ok]
      mean(is.finite(x)) >= 0.8 && length(unique(stats::na.omit(signif(x, 4)))) >= 10
    }, logical(1))
    cont <- cont[keep]
    cont <- unique(c(intersect("elevation", cont), intersect("typical", cont), cont))
    ok <- ok & stats::complete.cases(X[, cont, drop = FALSE])
    idx <- which(ok)
    if (length(idx) < 100) { msg("%s: only %d pixels with data: left out", rn, length(idx)); next }
    D <- X[idx, cont, drop = FALSE]
    D$y <- y[idx]; D$se <- if (is.null(se)) NA_real_ else se[idx]
    D$east <- (px$x[idx] - mean(px$x[idx])) / 1000; D$north <- (px$y[idx] - mean(px$y[idx])) / 1000
    D$block <- blocks[idx]
    scr <- screen_predictors(D, cont, max_r2_pair = max_r2_pair, max_r2 = max_r2, enabled = screen)
    out_scr[[rn]] <- cbind(response = rn, scr)
    cont <- scr$term[scr$kept]
    kk <- pmax(3, pmin(k, vapply(cont, function(v) length(unique(D[[v]])) - 1, numeric(1))))
    terms <- c(paste0("s(", cont, ", k = ", kk, ")"), if (spatial) paste0("s(east, north, k = ", k_spatial, ")"))
    labels <- c(cont, if (spatial) "location")
    form <- function(tt) stats::as.formula(paste("y ~", if (length(tt)) paste(tt, collapse = " + ") else "1"))
    fit_w <- function(tt, data, w) mgcv::bam(form(tt), data = data, weights = w, method = "fREML",
                                             discrete = any(grepl("^s\\(", tt)))
    has_se <- mean(is.finite(D$se)) > 0.5
    if (has_se) D$se[!is.finite(D$se)] <- stats::median(D$se, na.rm = TRUE)
    w <- rep(1, nrow(D)); tau2 <- NA
    if (has_se) {
      m0 <- fit_w(terms, D, w)
      tau2 <- max(stats::var(stats::residuals(m0)) - mean(D$se^2), 0.05 * stats::var(stats::residuals(m0)))
      w <- bound_weights(1 / (D$se^2 + tau2))
    }
    D$w <- w
    m <- fit_w(terms, D, D$w)
    sm <- summary(m)
    dev_full <- sm$dev.expl
    imp <- if (importance) do.call(rbind, lapply(seq_along(terms), function(i) {
      drop <- tryCatch(summary(fit_w(terms[-i], D, D$w))$dev.expl, error = function(e) NA)
      alone <- tryCatch(summary(fit_w(terms[i], D, D$w))$dev.expl, error = function(e) NA)
      data.frame(response = rn, term = labels[i], unique_dev = dev_full - drop, alone_dev = alone)
    })) else data.frame(response = rn, term = labels, unique_dev = NA, alone_dev = NA)
    # neighbouring pixels are alike: covariance of the coefficients from whole blocks, for the bands and p values
    bv <- block_vcov(m, D$w, D$block)
    imp <- merge(imp, term_table(if (is.null(bv)) sm else block_summary(m, bv), labels), by = "term", all.x = TRUE, sort = FALSE)
    cm <- tryCatch(mgcv::concurvity(m, full = TRUE), error = function(e) NULL)
    if (!is.null(cm)) {
      cn <- sub("^s\\((.*)\\)$", "\\1", colnames(cm)); cn[cn == "east,north"] <- "location"
      imp$concurvity <- unname(cm["estimate", match(imp$term, cn)])
      imp$concurvity_worst <- unname(cm["worst", match(imp$term, cn)])
    }
    imp$unique_share <- imp$unique_dev / sum(pmax(imp$unique_dev, 0), na.rm = TRUE)
    imp <- imp[order(-imp$unique_dev), ]
    cv <- block_cv(D, terms, labels, folds, fit_w, k_spatial)
    out_fit[[rn]] <- data.frame(response = rn, response_type = response, series = series,
                                period_start = resp$period[1], period_end = resp$period[2], units = resp$units[[rn]],
                                n = nrow(D), n_blocks = length(unique(D$block)), dev_expl = dev_full, r2_adj = sm$r.sq,
                                cv_r2 = cv[["full"]], cv_r2_no_location = cv[["no_location"]],
                                cv_r2_location_only = cv[["location_only"]], weighted = has_se,
                                tau = sqrt(tau2), mean_se = if (has_se) mean(D$se) else NA,
                                predictors = paste(cont, collapse = ";"), row.names = NULL)
    sh <- cbind(response = rn, kind = "partial", response_shapes(m, D, cont, bv))
    mg <- marginal_shapes(D, cont)
    if (!is.null(mg)) sh <- rbind(sh, cbind(response = rn, kind = "marginal", mg))
    out_imp[[rn]] <- imp; out_sh[[rn]] <- sh; models[[rn]] <- m
    top <- head(imp$term[imp$term != "location"], 3)
    msg("%s %s (%s %d-%d): n %d, deviance explained %.2f, block-CV R2 %.2f; strongest: %s", rn, response, series,
        resp$period[1], resp$period[2], nrow(D), dev_full, cv[["full"]], paste(top, collapse = ", "))
  }
  fit <- do.call(rbind, out_fit)
  if (is.null(fit)) return(invisible(NULL))
  imp <- do.call(rbind, out_imp); sh <- do.call(rbind, out_sh); scr <- do.call(rbind, out_scr)
  rownames(fit) <- rownames(imp) <- rownames(sh) <- rownames(scr) <- NULL
  desc <- shape_description(sh[sh$kind == "partial", ])
  imp <- merge(imp, desc, by = c("response", "term"), all.x = TRUE, sort = FALSE)
  imp <- imp[order(imp$response, -imp$unique_dev), ]
  dd <- dirname(rpath(ls, "drivers", "x"))
  for (x in list(list(fit, "fit"), list(imp, "importance"), list(sh, "shapes"), list(scr, "screening")))
    merge_rows_csv(file.path(dd, paste0("snow_drivers_", response, "_", x[[2]], ".csv")),
                   cbind(site = ls$site_name, x[[1]]), key = "response")
  # every pixel's predictors and responses (columns of other responses from earlier calls are kept)
  pt <- data.frame(pix = px$pix, x = px$x, y = px$y, P)
  for (rn in names(resp$values)) pt[[paste0(response, "_", rn)]] <- resp$values[[rn]]
  merge_cols_csv(file.path(dd, "snow_drivers_pixels.csv"), pt, key = "pix")
  if (plot) drivers_plot(dd, sh, imp, fit, response)
  invisible(list(fit = fit, importance = imp, shapes = sh, screening = scr, pixels = pt, models = models))
}

#' Default predictors of snow_drivers(), in priority order
#'
#' | predictor | what it stands for |
#' |---|---|
#' | `elevation` | temperature: when snow comes, how fast it melts |
#' | `log_dist_sea` | log10 distance (m + 30) to the sea (water at sea level): maritime climate, rain-on-snow, thaws |
#' | `radiation` | late-spring clear-sky direct radiation on the slope relative to flat ground (+ 25 % diffuse): melt energy, the energy side of aspect |
#' | `wind_shelter` | Winstral's Sx within 300 m, weighted by the drift rose of the image years (degrees; positive = sheltered): drift deposition vs scouring |
#' | `sky_view` | sky-view factor (0-1): longwave from the surroundings, shading |
#' | `slope` | steep slopes shed snow and hold less |
#' | `eastness` | east-west orientation: morning or afternoon sun; with a drift rose mostly described by wind_shelter already |
#' | `tpi_large`, `tpi_small` | topographic position at about 1 km (valley bottom vs ridge: cold air, exposure) and 150 m (hollows and knolls) |
#' The process-based predictors come first, so that where wind shelter and tpi_small (or eastness)
#' describe the same pattern, the screen keeps wind shelter.
#'
#' plus, for trend-type responses, the pixel's typical value of the same metric (placed right after
#' elevation). [screen_predictors()] then leaves out those that the earlier ones already describe.
#' @return Character vector.
#' @export
default_snow_predictors <- function() {
  c("elevation", "log_dist_sea", "radiation", "wind_shelter", "sky_view", "slope", "eastness", "tpi_large", "tpi_small")
}

#' Leave out predictors that others already describe
#'
#' Goes through the predictors in priority order and keeps one only where it varies independently of the
#' ones kept before it: (1) no single kept predictor reproduces it (R2 of a natural spline of that
#' predictor, `df` 4, at most `max_r2_pair`), and (2) the kept ones together, as an additive spline model,
#' do not reproduce it (R2 at most `max_r2`). As in ruska's `screen_predictors()`.
#' @param D Data frame with the predictors.
#' @param vars Predictors in priority order.
#' @param max_r2_pair,max_r2 Thresholds.
#' @param df Spline degrees of freedom.
#' @param n Pixels used (a sample).
#' @param enabled FALSE keeps all (the table is still made).
#' @return Data frame: term, kept, r2_pair (largest), pair_with, r2_joint, reason.
#' @export
screen_predictors <- function(D, vars, max_r2_pair = 0.7, max_r2 = 0.9, df = 4, n = 5000, enabled = TRUE) {
  idx <- seq_len(nrow(D))
  if (length(idx) > n) idx <- sort(sample(idx, n))
  Z <- D[idx, vars, drop = FALSE]
  r2 <- function(y, terms) {
    if (!length(terms)) return(0)
    m <- stats::lm(stats::as.formula(paste("y ~", paste(terms, collapse = " + "))), data = cbind(y = y, Z))
    max(0, summary(m)$r.squared)
  }
  sp <- function(v) if (length(unique(Z[[v]])) > df + 2) paste0("splines::ns(", v, ", ", df, ")") else v
  kept <- character(0)
  rows <- vector("list", length(vars))
  for (i in seq_along(vars)) {
    v <- vars[i]; y <- Z[[v]]
    pr <- vapply(kept, function(a) r2(y, sp(a)), numeric(1))
    jt <- r2(y, vapply(kept, sp, ""))
    best <- if (length(pr)) which.max(pr) else NA
    reason <- if (!is.na(best) && pr[best] > max_r2_pair) paste0("described by ", kept[best]) else
      if (jt > max_r2) "described by the predictors before it together" else ""
    keep <- !enabled || reason == ""
    if (keep) kept <- c(kept, v)
    rows[[i]] <- data.frame(term = v, kept = keep, r2_pair = if (is.na(best)) NA else unname(pr[best]),
                            pair_with = if (is.na(best)) NA else kept[best], r2_joint = jt,
                            reason = if (keep && reason != "") paste(reason, "(kept: screen off)") else reason)
  }
  do.call(rbind, rows)
}

# ---- internals --------------------------------------------------------------------------------------

# predictors of the sampled pixels, named as in default_snow_predictors()
snow_predictor_table <- function(ls, px) {
  f <- rfile(ls, "terrain_predictors.csv")
  tp <- if (file.exists(f) && file.mtime(f) >= file.mtime(lpath(ls, "pixels.rds")) &&
            (!file.exists(rfile(ls, "wind", "wind_rose.csv")) || file.mtime(f) >= file.mtime(rfile(ls, "wind", "wind_rose.csv"))))
    utils::read.csv(f) else terrain_predictors(ls)
  tp <- tp[match(px$pix, tp$pix), ]
  data.frame(elevation = px$elev, slope = px$slope * 180 / pi, radiation = px$rad_may, eastness = px$eastness,
             tpi_large = px$tpi_l, tpi_small = px$tpi_s, wind_shelter = tp$wind_shelter, sky_view = tp$sky_view,
             log_dist_sea = tp$log_dist_sea)
}

# per-pixel responses: values, SEs (trend types), the typical value of the same metric, units, period
snow_responses <- function(ls, px, response, metrics, series) {
  f <- rfile(ls, "pixel_trends.csv", old = "pixel_trends.csv")
  if (!file.exists(f)) stop("Run snow_trends() first")
  pt <- utils::read.csv(f); pt <- pt[match(px$pix, pt$pix), ]
  an <- read_annual(ls, series)
  yrs <- sort(unique(an$hyear))
  col <- function(m, x) { v <- pt[[paste0(m, "_", series, "_", x)]]; if (is.null(v)) rep(NA_real_, nrow(px)) else v }
  flag <- pt[[paste0("trend_flag_", series)]]
  comparable <- function(m) if (m == "scd") rep(TRUE, nrow(px)) else flag %in% c(0, 2) & is.finite(col(m, "trend"))
  vals <- list(); ses <- list(); typ <- list(); units <- list()
  for (m in metrics) {
    if (m == "continuity") {
      if (response != "typical") next
      cf <- rfile(ls, paste0("continuity_pixels_", series, ".csv"))
      if (!file.exists(cf)) { msg("continuity: no continuity_pixels_%s.csv (run snow_continuity()): left out", series); next }
      cp <- utils::read.csv(cf); v <- cp$cont[match(px$pix, cp$pix)]
      v[cp$no_season[match(px$pix, cp$pix)] >= 0.5] <- NA
      vals[[m]] <- v; units[[m]] <- "share of the season snow-covered"; next
    }
    mean_m <- col(m, "mean"); mean_m[!comparable(m)] <- NA
    if (response == "typical") {
      vals[[m]] <- mean_m; units[[m]] <- "days"
    } else if (response == "trend") {
      vals[[m]] <- col(m, "trend"); ses[[m]] <- col(m, "se"); typ[[m]] <- mean_m; units[[m]] <- "days per decade"
    } else if (response == "sen") {
      vals[[m]] <- col(m, "sen"); ses[[m]] <- (col(m, "sen_hi") - col(m, "sen_lo")) / 3.92
      typ[[m]] <- mean_m; units[[m]] <- "days per decade"
    } else {
      M <- annual_matrix(an, m, yrs, px$pix)
      if (m == "sdd") M[M >= 367] <- NA
      r <- ols_trend(M, yrs)
      fitm <- sweep(outer(yrs - mean(yrs), r$slope), 2, colMeans(M, na.rm = TRUE), `+`)
      v <- apply(M - fitm, 2, stats::sd, na.rm = TRUE)
      v[!comparable(m) | colSums(!is.na(M)) < 8] <- NA
      vals[[m]] <- v; typ[[m]] <- mean_m; units[[m]] <- "days (SD between years)"
    }
    if (m != "scd") vals[[m]][!comparable(m)] <- NA
  }
  list(values = vals, se = ses, typical = typ, units = units, period = range(yrs))
}

local_bound <- function(w, ratio) { m <- stats::median(w, na.rm = TRUE); pmin(pmax(w, m / ratio), m * ratio) }
bound_weights <- function(w, ratio = 5) { w <- local_bound(w, ratio); w / mean(w) }

term_table <- function(sm, labels) {
  st <- as.data.frame(sm$s.table)
  nm <- sub("^s\\((.*)\\)$", "\\1", rownames(st)); nm[nm == "east,north"] <- "location"
  data.frame(term = nm, edf = st$edf, stat = st[, 3], p = st[, 4])
}

block_cv <- function(D, terms, labels, folds, fit_w, k_spatial = 10) {
  ub <- unique(D$block)
  if (length(ub) < folds * 2) return(c(full = NA, no_location = NA, location_only = NA))
  fb <- sample(rep_len(seq_len(folds), length(ub)))
  fold <- fb[match(D$block, ub)]
  sets <- list(full = terms, no_location = terms[labels != "location"],
               location_only = paste0("s(east, north, k = ", k_spatial, ")"))
  vapply(names(sets), function(s) {
    tt <- sets[[s]]
    if (!length(tt)) return(NA_real_)
    pred <- rep(NA_real_, nrow(D))
    for (f in seq_len(folds)) {
      tr <- fold != f
      mm <- tryCatch(fit_w(tt, D[tr, ], D$w[tr]), error = function(e) NULL)
      if (is.null(mm)) next
      pred[!tr] <- tryCatch(as.numeric(stats::predict(mm, D[!tr, ])), error = function(e) NA)
    }
    k <- is.finite(pred)
    1 - sum(D$w[k] * (D$y[k] - pred[k])^2) / sum(D$w[k] * (D$y[k] - stats::weighted.mean(D$y[k], D$w[k]))^2)
  }, numeric(1))
}

response_shapes <- function(m, D, cont, bv = NULL) {
  base <- as.data.frame(lapply(D[, c(cont, "east", "north"), drop = FALSE], stats::median))
  q <- if (is.null(bv)) 1.96 else stats::qt(0.975, bv$n_blocks - 1)
  out <- list()
  for (v in cont) {
    g <- seq(stats::quantile(D[[v]], 0.02), stats::quantile(D[[v]], 0.98), length.out = 50)
    nd <- base[rep(1, length(g)), , drop = FALSE]; nd[[v]] <- g
    pt <- stats::predict(m, nd, type = "terms", se.fit = TRUE)
    cl <- grep(paste0("^s\\(", v, "\\)$"), colnames(pt$fit), value = TRUE)
    if (!length(cl)) next
    se <- pt$se.fit[, cl]
    if (!is.null(bv)) {
      # the SE of the block covariance, but never below mgcv's for independent pixels
      sm <- m$smooth[[which(vapply(m$smooth, function(x) identical(x$term, v), logical(1)))[1]]]
      j <- sm$first.para:sm$last.para
      X <- stats::predict(m, nd, type = "lpmatrix")[, j, drop = FALSE]
      se <- pmax(se, sqrt(pmax(rowSums((X %*% bv$V[j, j, drop = FALSE]) * X), 0)))
    }
    out[[v]] <- data.frame(term = v, x = g, effect = pt$fit[, cl], lo = pt$fit[, cl] - q * se,
                           hi = pt$fit[, cl] + q * se)
  }
  do.call(rbind, out)
}

# Covariance of the coefficients of a weighted additive model (Gaussian, mgcv) whose residuals are alike
# within spatial blocks: the block jackknife (coefficients without each block in turn, exact without
# refitting for given smoothing parameters), plus the smoothing bias as in mgcv's Bayesian covariance
# (Vp - Ve). With independent pixels assumed, 95 % bands of partial effects held the simulated truth in
# only 17-37 % of cases (residuals correlated over 120-480 m, 10 000 pixels, 48 blocks of 1 km); with this
# covariance in 83-91 %. NULL with fewer than 5 blocks. (Also in the ruska package.)
block_vcov <- function(m, w, block) {
  ix <- split(seq_along(block), block); G <- length(ix)
  B <- m$Vp / m$sig2                                # inverse of the penalised system X'WX + S
  P <- tryCatch(solve(B), error = function(e) NULL)
  if (G < 5 || is.null(P)) return(NULL)
  X <- stats::predict(m, type = "lpmatrix"); r <- as.numeric(m$y - m$fitted.values)
  d <- vapply(ix, function(i) {
    Xw <- X[i, , drop = FALSE] * w[i]; u <- crossprod(Xw, r[i])
    tryCatch(solve(P - crossprod(Xw, X[i, , drop = FALSE]), u, tol = 1e-10), error = function(e) B %*% u)[, 1]
  }, numeric(ncol(X)))
  list(V = tcrossprod(d) * (G - 1) / G + (m$Vp - m$Ve), n_blocks = G)
}
# mgcv's summary with the block covariance (tests of the terms)
block_summary <- function(m, bv) { m$Vp <- m$Ve <- bv$V; summary(m) }

marginal_shapes <- function(D, cont, bins = 10) {
  wm <- function(y, w) sum(w * y) / sum(w)
  mu <- wm(D$y, D$w)
  res <- list()
  for (v in cont) {
    br <- unique(stats::quantile(D[[v]], seq(0, 1, length.out = bins + 1)))
    if (length(br) < 3) next
    g <- cut(D[[v]], br, include.lowest = TRUE)
    st <- do.call(rbind, lapply(split(seq_len(nrow(D)), g, drop = TRUE), function(i) {
      m <- wm(D$y[i], D$w[i]); ne <- sum(D$w[i])^2 / sum(D$w[i]^2)
      se <- sqrt(sum(D$w[i] * (D$y[i] - m)^2) / sum(D$w[i]) / max(ne - 1, 1))
      # pixels of a block are alike: the SE of the mean from the blocks' sums
      b <- rowsum(D$w[i] * (D$y[i] - m), D$block[i])[, 1]
      if (length(b) > 1) se <- max(se, sqrt(sum(b^2) * length(b) / (length(b) - 1)) / sum(D$w[i]))
      c(m = m, se = se)
    }))
    xm <- tapply(D[[v]], g, stats::median)
    res[[v]] <- data.frame(term = v, x = as.numeric(xm[rownames(st)]), effect = st[, "m"] - mu,
                           lo = st[, "m"] - mu - 1.96 * st[, "se"], hi = st[, "m"] - mu + 1.96 * st[, "se"])
  }
  if (!length(res)) return(NULL)
  out <- do.call(rbind, res); rownames(out) <- NULL
  out
}

shape_description <- function(sh) {
  if (!nrow(sh)) return(data.frame(response = character(0), term = character(0), shape = character(0),
                                   effect_range = numeric(0), x_at_max = numeric(0)))
  do.call(rbind, lapply(split(sh, list(sh$response, sh$term), drop = TRUE), function(s) {
    e <- s$effect; nn <- length(e)
    sig <- any(s$lo > 0 | s$hi < 0)
    imax <- which.max(e); imin <- which.min(e)
    inner <- function(i) i > 0.1 * nn && i < 0.9 * nn
    shape <- if (!sig) "flat" else if (inner(imax) && e[imax] - max(e[1], e[nn]) > 0.25 * diff(range(e))) "hump" else
      if (inner(imin) && min(e[1], e[nn]) - e[imin] > 0.25 * diff(range(e))) "valley" else
        if (e[nn] > e[1]) "rising" else "falling"
    data.frame(response = s$response[1], term = s$term[1], shape = shape, effect_range = diff(range(e)),
               x_at_max = s$x[imax])
  }))
}

# write a table, replacing only the rows of the keys it holds (rows of other responses stay)
merge_rows_csv <- function(f, x, key = "response") {
  if (file.exists(f)) {
    old <- tryCatch(utils::read.csv(f, stringsAsFactors = FALSE), error = function(e) NULL)
    if (!is.null(old) && key %in% names(old)) {
      old <- old[!old[[key]] %in% x[[key]], , drop = FALSE]
      if (nrow(old)) {
        cols <- union(names(x), names(old))
        for (cn in setdiff(cols, names(old))) old[[cn]] <- NA
        for (cn in setdiff(cols, names(x))) x[[cn]] <- NA
        x <- rbind(old[, cols], x[, cols])
      }
    }
  }
  utils::write.csv(x, f, row.names = FALSE)
  invisible(f)
}

# write a table, keeping the columns of an earlier version that this one does not have (same rows by key)
merge_cols_csv <- function(f, x, key = "pix") {
  if (file.exists(f)) {
    old <- tryCatch(utils::read.csv(f, stringsAsFactors = FALSE), error = function(e) NULL)
    if (!is.null(old) && key %in% names(old)) {
      extra <- setdiff(names(old), names(x))
      if (length(extra)) x <- cbind(x, old[match(x[[key]], old[[key]]), extra, drop = FALSE])
    }
  }
  utils::write.csv(x, f, row.names = FALSE)
  invisible(f)
}

drivers_plot <- function(dd, sh, imp, fit, response) {
  fd <- file.path(dd, "figures"); dir.create(fd, recursive = TRUE, showWarnings = FALSE)
  for (rn in unique(sh$response)) {
    im <- imp[imp$response == rn & imp$term != "location", ]
    terms <- im$term[order(-im$unique_dev)]
    terms <- terms[terms %in% sh$term[sh$response == rn]]
    if (!length(terms)) next
    nc <- min(4, length(terms)); nr <- ceiling(length(terms) / nc)
    grDevices::png(file.path(fd, paste0("snow_drivers_", response, "_", rn, ".png")),
                   width = 3.2 * nc, height = 2.8 * nr + 0.4, units = "in", res = 150)
    graphics::par(mfrow = c(nr, nc), mar = c(3.8, 3.8, 2.2, 0.8), mgp = c(2.2, 0.6, 0), oma = c(0.8, 0, 1.6, 0))
    s0 <- sh[sh$response == rn, ]
    yl <- range(c(s0$lo[s0$kind == "partial"], s0$hi[s0$kind == "partial"], s0$effect[s0$kind == "marginal"]), na.rm = TRUE)
    for (t in terms) {
      s <- s0[s0$term == t & s0$kind == "partial", ]; g <- s0[s0$term == t & s0$kind == "marginal", ]
      u <- im$unique_dev[im$term == t]
      cc <- if ("concurvity" %in% names(im)) im$concurvity[im$term == t] else NA
      graphics::plot(s$x, s$effect, type = "n", ylim = yl, xlab = t, ylab = "effect",
                     main = sprintf("%s (%.1f %%)%s", t, 100 * u, if (isTRUE(cc > 0.9)) sprintf(", concurvity %.2f", cc) else ""),
                     cex.main = 0.9, font.main = 1)
      graphics::polygon(c(s$x, rev(s$x)), c(s$lo, rev(s$hi)), col = grDevices::adjustcolor("#1565C0", 0.25), border = NA)
      if (nrow(g)) { graphics::segments(g$x, g$lo, g$x, g$hi, col = "grey45"); graphics::points(g$x, g$effect, pch = 1, col = "grey45", cex = 0.8) }
      graphics::lines(s$x, s$effect, col = "#1565C0", lwd = 2)
      graphics::abline(h = 0, col = "grey60")
    }
    fr <- fit[fit$response == rn, ]
    graphics::mtext(sprintf("%s %s (%s %d-%d): deviance explained %.2f, block-CV R2 %.2f (%s)", rn, response, fr$series,
                            fr$period_start, fr$period_end, fr$dev_expl, fr$cv_r2, fr$units), outer = TRUE, cex = 0.85)
    graphics::mtext("blue: partial effect (other predictors held fixed); grey circles: raw weighted means in bins of the predictor",
                    side = 1, outer = TRUE, cex = 0.6, line = -0.4, col = "grey30")
    grDevices::dev.off()
  }
  invisible(NULL)
}
