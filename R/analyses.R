# Analyses of a reconstructed landscape ------------------------------------------------------------------
#
#   landscape_snow()     how much of the landscape is snow-covered, day by day, and how that changed
#   climate_controls()   which seasonal weather drives each pixel's melt-out, and how that varies in space
#   thermal_exposure()   heat and radiation sums of the snow-free period, and how much of their change
#                        comes from earlier melt rather than warmer weather
#   (where the snow lies longest and changed most: snow_drivers(), R/snow_drivers.R)
#   downscale_weather()  daily temperature and radiation at 30 m (lapse rate, terrain), on demand
#
# All write to `results/` in the landscape folder; kinos_summary() gathers the key numbers into `summary/`.

# design weights of the random pixels (study points get 0), summing to 1
design_weights <- function(px) {
  w <- ifelse(px$type == "random" & is.finite(px$design_w), px$design_w, 0)
  if (sum(w) <= 0) w <- as.numeric(px$type == "random")
  w / sum(w)
}

analysis_dir <- function(ls) {
  dirname(rpath(ls, "x"))
}

# 1-column trend of a series against its years (OLS, AR(1)-adjusted SE) and its Theil-Sen slope with
# the 95 % interval and the Mann-Kendall z, per decade
trend_dec <- function(y, t) {
  ok <- is.finite(y)
  if (sum(ok) < 8) return(c(trend = NA_real_, se = NA_real_, n = sum(ok), sen = NA_real_, sen_lo = NA_real_,
                            sen_hi = NA_real_, mk_z = NA_real_))
  r <- ols_trend(matrix(y, ncol = 1), t)
  sn <- sen_trend(matrix(y[ok], ncol = 1), t[ok], ac = r$ac)
  c(trend = 10 * r$slope, se = 10 * r$se, n = r$n, sen = 10 * sn$slope, sen_lo = 10 * sn$lo, sen_hi = 10 * sn$hi,
    mk_z = sn$mk_z)
}

# centred running mean that keeps the ends (shorter windows there)
run_mean <- function(x, k = 7) {
  if (k <= 1) return(x)
  n <- length(x); h <- k %/% 2
  cs <- c(0, cumsum(x))
  lo <- pmax(1, seq_len(n) - h); hi <- pmin(n, seq_len(n) + h)
  (cs[hi + 1] - cs[lo]) / (hi - lo + 1)
}

hy_dates <- function(y, hs, nd) hydro_start(y, hs) + seq_len(nd) - 1

# quintile of each value (1-5; fewer groups where values repeat, one where all are the same)
quintile <- function(x) {
  b <- unique(stats::quantile(x, seq(0, 1, 0.2), na.rm = TRUE))
  if (length(b) < 2) rep(1L, length(x)) else cut(x, b, include.lowest = TRUE, labels = FALSE)
}

# cluster-robust (by group) weighted least squares on standardised predictors. Predictors that are constant, or
# that the ones before them already hold (exactly collinear), are left out; NULL with fewer than min_n pixels
wls_std <- function(y, X, w, group, min_n = 30) {
  ok <- is.finite(y) & stats::complete.cases(X) & is.finite(w) & w > 0
  if (sum(ok) < min_n) return(NULL)
  y <- y[ok]; X <- X[ok, , drop = FALSE]; w <- w[ok]; group <- group[ok]
  keep <- apply(X, 2, function(v) stats::sd(v) > 0)
  X <- X[, keep, drop = FALSE]
  Z <- scale(X); ys <- (y - stats::weighted.mean(y, w))
  W <- w / mean(w)
  q <- qr(cbind(1, Z) * sqrt(W))
  Z <- Z[, setdiff(sort(q$pivot[seq_len(q$rank)]), 1) - 1, drop = FALSE]
  if (!ncol(Z)) return(NULL)
  D <- cbind(1, Z)
  XtWX <- crossprod(D, D * W)
  b <- solve(XtWX, crossprod(D, W * ys))
  e <- as.vector(ys - D %*% b)
  meat <- Reduce(`+`, lapply(split(seq_along(e), group), function(i) {
    u <- crossprod(D[i, , drop = FALSE], W[i] * e[i]); u %*% t(u)
  }))
  bread <- solve(XtWX)
  V <- bread %*% meat %*% bread
  r2 <- 1 - sum(W * e^2) / sum(W * (ys - stats::weighted.mean(ys, W))^2)
  # partial R2 of each predictor: drop it, refit
  pr2 <- vapply(seq_len(ncol(Z)), function(j) {
    Dj <- D[, -(j + 1), drop = FALSE]
    bj <- solve(crossprod(Dj, Dj * W), crossprod(Dj, W * ys))
    ej <- as.vector(ys - Dj %*% bj)
    1 - sum(W * e^2) / sum(W * ej^2)
  }, numeric(1))
  data.frame(predictor = colnames(Z), coef_per_sd = b[-1], se = sqrt(diag(V))[-1],
             p = 2 * stats::pnorm(-abs(b[-1] / sqrt(diag(V))[-1])), partial_r2 = pr2, r2 = r2, n = length(y),
             row.names = NULL)
}

pixel_predictors <- function(px) {
  data.frame(elevation = px$elev, slope = px$slope * 180 / pi, northness = px$northness, eastness = px$eastness,
             tpi_150m = px$tpi_s, tpi_1km = px$tpi_l, radiation_index = px$rad_may)
}

# ---- 1. landscape snow cover ----------------------------------------------------------------------------

#' Snow cover of the whole landscape through time
#'
#' Pixel-free summaries: the share of the landscape that is snow-covered on each day (the design-weighted
#' mean of the daily snow probabilities of the sampled pixels, so it estimates the snow-covered area of the
#' whole landscape), and per hydrological year:
#' * `snow_days`: the landscape's mean number of snow-covered days (snow-covered area x days / area);
#' * `melt90`, `melt50`, `melt10`: the first day after the start of the melt season (`melt_from`, day 123
#'   of the hydrological year) on which the snow-covered share (7-day running mean) falls below 90, 50 and
#'   10 % (start, middle and end of the landscape's melt); NA if it never does;
#' * `onset50`: the first day of the hydrological year on which the share reaches 50 %;
#' * `min_cover`: the smallest share of the year (snow left at the end of summer);
#' * monthly mean shares.
#'
#' Trends are least squares per decade with AR(1)-adjusted standard errors.
#'
#' Series: `model` (the model alone, every hindcast year: consistent through time), `recon` (the
#' image-anchored reconstruction, Landsat years) and `combined` (the reconstruction, with the model's
#' years before it shifted by the mean difference reconstruction - model of the overlapping years, per
#' metric, as [read_annual()] does per pixel). The daily probabilities come from [reconstruct_snow()] and
#' [model_daily()] (run here if needed).
#'
#' @param ls A landscape after [reconstruct_snow()].
#' @param periods Optional named list of `c(first, last)` hydrological years per series.
#' @param smooth_days Running mean (days) for the threshold dates.
#' **Daily snow-covered area of the whole period** (`landscape_sca_daily.csv.gz`): the reconstruction
#' in the image years, the model before them shifted by the mean difference reconstruction - model of
#' the same day of the year (overlap years, smoothed over 31 days), as a share (`sca`) and in km2
#' (`sca_km2`) of the analysed area: the land outside the excluded land cover (forest, water, built-up,
#' cropland and their buffers, by default), glaciers and, with the treeline mask, the forest belt. Its
#' standard error (`se`) is the sampling error of the stratified pixel sample, and before the images
#' also the model's error (SD of reconstruction - shifted model by day of the year over the overlap
#' years). The uncertainty of the reconstruction itself is not included. `sca_model` and `sca_recon` are
#' the two series as they are.
#'
#' @return A list (`sca`, `annual`, `monthly`, `trends`), invisibly; the same as CSV in `results/`
#'   (`landscape_sca_daily.csv.gz`, `landscape_annual.csv`, `landscape_monthly.csv`, `landscape_trends.csv`).
#' @export
landscape_snow <- function(ls, periods = NULL, smooth_days = 7) {
  check_landscape(ls)
  if (!length(daily_years(ls, "recon"))) stop("No daily reconstruction stored: run reconstruct_snow() again")
  if (!length(daily_years(ls, "model"))) ls <- model_daily(ls)
  px <- read_pixels(ls); w <- design_weights(px); hs <- season_of(ls)$start
  # stratified design: random pixels, stratum shares of the valid area and pixels per stratum
  rnd <- which(px$type == "random" & is.finite(px$design_w))
  g <- factor(px$stratum[rnd]); nh <- tabulate(g); Nh <- as.numeric(tapply(px$design_w[rnd], g, function(v) v[1])) * nh
  Wh <- Nh / sum(Nh)
  sampling_se <- function(P) {               # SE of the stratified mean, per day (columns of P)
    X <- P[rnd, , drop = FALSE]
    m <- rowsum(X, g) / nh; m2 <- rowsum(X^2, g) / nh
    s2 <- pmax(m2 - m^2, 0) * nh / pmax(nh - 1, 1)
    fpc <- 1 - nh / Nh
    sqrt(colSums(Wh^2 * fpc * s2 / nh))
  }
  daily <- list(); annual <- list(); monthly <- list()
  for (sr in c("recon", "model")) {
    for (y in daily_years(ls, sr)) {
      P <- read_daily(ls, sr, y)
      nd <- sum(!is.na(P[1, ]))
      scf <- as.vector(crossprod(w, P[, seq_len(nd), drop = FALSE]))
      se <- sampling_se(P[, seq_len(nd), drop = FALSE])
      dt <- hy_dates(y, hs, nd)
      sm <- run_mean(scf, smooth_days)
      first_below <- function(x) { i <- which(seq_len(nd) >= 123 & sm < x); if (length(i)) i[1] else NA_integer_ }
      on <- which(seq_len(nd) <= 182 & sm >= 0.5)
      daily[[paste(sr, y)]] <- data.frame(series = sr, hyear = y, hday = seq_len(nd), date = dt, cover = scf, se_sampling = se)
      annual[[paste(sr, y)]] <- data.frame(series = sr, hyear = y, snow_days = sum(scf), melt90 = first_below(0.9),
                                           melt50 = first_below(0.5), melt10 = first_below(0.1),
                                           onset50 = if (length(on)) on[1] else NA_integer_, min_cover = min(sm))
      mo <- as.integer(format(dt, "%m"))
      monthly[[paste(sr, y)]] <- data.frame(series = sr, hyear = y, month = sort(unique(mo)),
                                            cover = as.vector(tapply(scf, mo, mean)))
    }
  }
  daily <- do.call(rbind, daily); annual <- do.call(rbind, annual); monthly <- do.call(rbind, monthly)
  sca <- daily_sca(daily, ls$detected$info$n_valid * 900 / 1e6)
  # combined: reconstruction, and the model before it shifted by the mean difference of the overlap
  comb <- function(tab, keys, vars) {
    r <- tab[tab$series == "recon", ]; m <- tab[tab$series == "model", ]
    both <- merge(r, m, by = keys, suffixes = c("_r", "_m"))
    add <- m[!m$hyear %in% r$hyear & m$hyear < min(r$hyear), ]
    for (v in vars) {
      if (length(keys) > 1) {
        off <- tapply(both[[paste0(v, "_r")]] - both[[paste0(v, "_m")]], both[[keys[2]]], mean, na.rm = TRUE)
        add[[v]] <- add[[v]] + off[as.character(add[[keys[2]]])]
      } else add[[v]] <- add[[v]] + mean(both[[paste0(v, "_r")]] - both[[paste0(v, "_m")]], na.rm = TRUE)
    }
    add$series <- "combined"; r$series <- "combined"
    rbind(add, r)
  }
  avars <- c("snow_days", "melt90", "melt50", "melt10", "onset50", "min_cover")
  annual <- rbind(annual, comb(annual, "hyear", avars))
  annual$min_cover <- pmin(pmax(annual$min_cover, 0), 1)
  monthly <- rbind(monthly, comb(monthly, c("hyear", "month"), "cover"))
  monthly$cover <- pmin(pmax(monthly$cover, 0), 1)
  # assess_reliability(): leave out what the images or the model cannot carry
  rel <- read_reliability(ls)
  if (!is.null(rel)) {
    fr <- min(daily_years(ls, "recon"))
    annual <- filter_landscape(annual, rel, fr); monthly <- filter_landscape(monthly, rel, fr)
    sca <- filter_landscape(sca, rel, fr, cols = list(scd = c("sca", "se", "sca_model", "sca_recon", "sca_km2", "se_km2")))
    sca <- sca[!is.na(sca$sca), ]
  }

  per <- function(sr, yrs) {
    p <- periods[[sr]]
    if (is.null(p)) range(yrs) else p
  }
  tr <- list()
  for (sr in unique(annual$series)) {
    a <- annual[annual$series == sr, ]; pr <- per(sr, a$hyear); a <- a[a$hyear >= pr[1] & a$hyear <= pr[2], ]
    for (v in avars) {
      k <- trend_dec(a[[v]], a$hyear)
      tr[[paste(sr, v)]] <- data.frame(series = sr, metric = v, first = pr[1], last = pr[2], mean = mean(a[[v]], na.rm = TRUE),
                                       trend_per_decade = k[["trend"]], se = k[["se"]], n_years = k[["n"]],
                                       sen_per_decade = k[["sen"]], sen_lo = k[["sen_lo"]], sen_hi = k[["sen_hi"]],
                                       mk_z = k[["mk_z"]], unit = if (v == "min_cover") "share" else "days")
    }
    m <- monthly[monthly$series == sr & monthly$hyear >= pr[1] & monthly$hyear <= pr[2], ]
    for (mo in sort(unique(m$month))) {
      mm <- m[m$month == mo, ]
      k <- trend_dec(mm$cover, mm$hyear)
      tr[[paste(sr, mo)]] <- data.frame(series = sr, metric = sprintf("cover_%s", month.abb[mo]), first = pr[1], last = pr[2],
                                        mean = mean(mm$cover, na.rm = TRUE), trend_per_decade = k[["trend"]], se = k[["se"]],
                                        n_years = k[["n"]], sen_per_decade = k[["sen"]], sen_lo = k[["sen_lo"]],
                                        sen_hi = k[["sen_hi"]], mk_z = k[["mk_z"]], unit = "share")
    }
  }
  tr <- do.call(rbind, tr); rownames(tr) <- NULL
  d <- analysis_dir(ls)
  write_csv_gz(sca, file.path(d, "landscape_sca_daily.csv.gz"))
  utils::write.csv(annual, file.path(d, "landscape_annual.csv"), row.names = FALSE)
  utils::write.csv(monthly, file.path(d, "landscape_monthly.csv"), row.names = FALSE)
  utils::write.csv(tr, file.path(d, "landscape_trends.csv"), row.names = FALSE)
  k <- tr[tr$series == "combined" & tr$metric %in% c("snow_days", "melt50"), ]
  msg("%s: landscape snow (combined %d-%d): snow days %.0f, trend %+.1f d/decade; 50 %% snow-free on day %.0f, trend %+.1f d/decade",
      ls$site_name, k$first[1], k$last[1], k$mean[1], k$trend_per_decade[1], k$mean[2], k$trend_per_decade[2])
  invisible(list(sca = sca, annual = annual, monthly = monthly, trends = tr))
}

# The daily snow-covered area of the whole period: the reconstruction where there are images, the model
# before them, shifted by the mean difference reconstruction - model of the same day of the hydrological
# year (overlap years, 31-day running mean). SE: the sampling SE of the pixel design; before the images
# also the model's error, the SD of reconstruction - shifted model over the overlap years by day
# (31-day running mean).
daily_sca <- function(daily, area_km2) {
  r <- daily[daily$series == "recon", ]; m <- daily[daily$series == "model", ]
  key <- function(x) paste(x$hyear, x$hday)
  both <- merge(r[, c("hyear", "hday", "cover")], m[, c("hyear", "hday", "cover")], by = c("hyear", "hday"), suffixes = c("_r", "_m"))
  dif <- both$cover_r - both$cover_m
  off <- tapply(dif, both$hday, mean); off <- run_mean(as.numeric(off[as.character(1:366)]), 31)
  off[is.na(off)] <- 0
  err <- tapply(dif - off[both$hday], both$hday, stats::sd); err <- run_mean(as.numeric(err[as.character(1:366)]), 31)
  err[is.na(err)] <- max(err, na.rm = TRUE)
  first_recon <- min(r$hyear)
  pre <- m[m$hyear < first_recon, ]
  out <- rbind(
    data.frame(date = pre$date, hyear = pre$hyear, hday = pre$hday, source = "model",
               sca = pmin(pmax(pre$cover + off[pre$hday], 0), 1),
               se = sqrt(pre$se_sampling^2 + err[pre$hday]^2)),
    data.frame(date = r$date, hyear = r$hyear, hday = r$hday, source = "recon", sca = r$cover, se = r$se_sampling))
  out$sca_model <- m$cover[match(key(out), key(m))]
  out$sca_recon <- r$cover[match(key(out), key(r))]
  out$sca_km2 <- out$sca * area_km2; out$se_km2 <- out$se * area_km2
  out <- out[order(out$date), ]
  num <- c("sca", "se", "sca_model", "sca_recon"); out[num] <- lapply(out[num], round, 4)
  out$sca_km2 <- round(out$sca_km2, 3); out$se_km2 <- round(out$se_km2, 3)
  rownames(out) <- NULL
  out
}

# ---- 2. climate controls of melt-out ----------------------------------------------------------------------

# Shapley (LMG) decomposition of R2 among the columns of X: each predictor's mean R2 increment over all
# orders of entry
lmg <- function(y, X) {
  p <- ncol(X); n <- length(y)
  subsets <- expand.grid(rep(list(c(FALSE, TRUE)), p))
  r2 <- apply(subsets, 1, function(s) {
    if (!any(s)) return(0)
    f <- stats::lm.fit(cbind(1, X[, s, drop = FALSE]), y)
    1 - sum(f$residuals^2) / sum((y - mean(y))^2)
  })
  key <- apply(subsets, 1, function(s) sum(2^(which(s) - 1)))
  R2 <- numeric(2^p); R2[key + 1] <- r2
  sh <- numeric(p)
  for (j in seq_len(p)) {
    for (k in seq_len(2^p) - 1) {
      if (bitwAnd(k, 2^(j - 1)) != 0) next
      s <- sum(bitwAnd(k, 2^(seq_len(p) - 1)) != 0)
      wgt <- factorial(s) * factorial(p - s - 1) / factorial(p)
      sh[j] <- sh[j] + wgt * (R2[k + 2^(j - 1) + 1] - R2[k + 1])
    }
  }
  list(share = sh, r2 = R2[2^p])
}

#' Seasonal climate controls of melt-out per pixel
#'
#' For each pixel, the year-to-year melt-out (`sdd`) is regressed on four weather variables of the same
#' year at the pixel's elevation, in windows set by the pixel's own mean melt-out day `m` (so they do not
#' depend on the year's melt itself):
#' * `acc_snowfall`: snowfall from the start of the hydrological year to `m - melt_days` (accumulation);
#' * `acc_temperature`: mean air temperature over the same accumulation window (warm winters: rain,
#'   mid-winter melt, denser snow);
#' * `melt_warmth`: positive degree days over the `melt_days` days before `m` (melt period);
#' * `melt_radiation`: mean shortwave radiation over the same melt window.
#'
#' Years in which the snow survived the summer are left out (pixels where it survived in more than 20 %
#' of the years are not analysed). Per pixel:
#' * coefficients in days of melt-out per standard deviation of each variable (`b_*`) and per unit
#'   (`u_*`: per mm, per degree, per degree day, per W m-2);
#' * `r2`, the year-to-year variance of melt-out that the four variables explain, and `r2_adj`, the same
#'   adjusted for the number of predictors (four predictors explain a tenth of 43 years and nearly a third
#'   of 15 years by chance; compare pixels, series and landscapes by `r2_adj`);
#' * the share of the explained year-to-year variance due to each variable (Shapley / LMG decomposition,
#'   `share_*`, summing to R2), and grouped: `winter_share` (accumulation period) against `spring_share`
#'   (melt period), and `temperature_share` (accumulation temperature + melt warmth) against
#'   `precipitation_share` and `radiation_share`, each as a fraction of R2;
#' * the melt-out trend explained by the trend of each variable (`contrib_*`: unit coefficient x the
#'   variable's trend, days per decade) and their sum (`explained_trend`), next to the actual trend.
#'
#' Across pixels, the shares and contributions are related to elevation, mean snow-cover duration,
#' slope, northness, eastness, topographic position and the radiation index (design-weighted least
#' squares on standardised predictors, standard errors robust within pixel clusters), and summarised by
#' quintiles of mean snow-cover duration and elevation.
#'
#' Series: `recon` (default) uses the image-anchored years only, which keeps the regression an empirical
#' one; with `combined` or `model` the years before the images come from the daily model, which was
#' itself fitted to the weather, so the relation partly reflects what the model learned. The reconstruction
#' leans on that model too where a year has few images; `images` leaves it out altogether: melt-out is the
#' middle between the last snowy and the first snow-free image, in pixel-years where the two are at most
#' `max_bracket_days` (setting `reliability`) apart. [run_kinos()] runs both; if the shares and coefficients
#' agree, the controls are not an echo of the model (Kilpisjarvi: R2 0.71 and 0.68, temperature share 0.70
#' and 0.65, melt warmth -6.7 and -6.8 days per SD). Its files end in `_images`.
#'
#' @param ls A landscape after [reconstruct_snow()].
#' @param series `"recon"`, `"combined"`, `"model"` or `"images"`.
#' @param period Optional `c(first, last)` hydrological years.
#' @param melt_days Length of the melt window (days before the mean melt-out).
#' @param min_years Fewest snow-free years a pixel needs (four predictors are estimated). With fewer than 30
#'   such pixels, as in short records (Sentinel-2), the analysis is left out with a message.
#' @return A list (`pixels`, `relations`, `bins`, `summary`), invisibly; CSV in `results/`
#'   (`climate_controls_pixels.csv`, `climate_controls_relations.csv`, `climate_controls_bins.csv`,
#'   `climate_controls_summary.csv`).
#' @export
climate_controls <- function(ls, series = c("recon", "combined", "model", "images"), period = NULL, melt_days = 60,
                             min_years = 15) {
  check_landscape(ls); series <- match.arg(series)
  kit <- readRDS(lpath(ls, "model", "kit.rds"))
  hs <- kit$hydro_start_month
  px <- read_pixels(ls); w <- design_weights(px)
  an <- if (series == "images") image_melt(ls) else read_annual(ls, series)
  tables <- c("pixels", "relations", "bins", "summary")
  files <- setNames(file.path(analysis_dir(ls), paste0("climate_controls_", tables, if (series == "images") "_images", ".csv")), tables)
  if (!any(is.finite(an$sdd))) {
    msg("%s: climate controls of melt-out left out: no melt-out here (results/diagnostics/reliability.csv)", ls$site_name)
    unlink(files)
    return(invisible(NULL))
  }
  if (!is.null(period)) an <- an[an$hyear >= period[1] & an$hyear <= period[2], ]
  yrs <- sort(unique(an$hyear))
  W <- make_weather(kit$weather_daily, kit$bands, kit$z_ref, kit$lat, kit$weather_settings)
  SW <- kit$weather_daily$SW
  S <- rerun_matrix(an, "sdd", yrs, px$pix); S <- pmin(S, 367)
  SC <- rerun_matrix(an, "scd", yrs, px$pix)
  start <- match(hydro_start(yrs, hs), W$dates)
  okY <- !is.na(start)
  vars <- c("acc_snowfall", "acc_temperature", "melt_warmth", "melt_radiation")
  units <- c("mm", "degC", "degree day", "W m-2")
  res <- vector("list", nrow(px))
  drv_trend <- matrix(NA_real_, nrow(px), 4)
  for (i in seq_len(nrow(px))) {
    s <- S[, i]; surv <- s >= 367
    share <- mean(surv[okY], na.rm = TRUE)
    if (!is.finite(share) || share > 0.2) next
    m <- round(mean(s[okY & !surv], na.rm = TRUE)); if (!is.finite(m) || m <= melt_days + 10) next
    b <- px$band[i]
    X <- t(vapply(seq_along(yrs), function(k) {
      if (!okY[k] || start[k] + m - 1 > length(W$dates)) return(rep(NA_real_, 4))
      a <- start[k]:(start[k] + m - melt_days - 1); mw <- (start[k] + m - melt_days):(start[k] + m - 1)
      c(sum(W$raw$snowf[a, b]), mean(W$raw$T[a, b]), sum(W$raw$pdd[mw, b]), mean(SW[mw]))
    }, numeric(4)))
    colnames(X) <- vars
    for (j in 1:4) drv_trend[i, j] <- trend_dec(X[, j], yrs)[["trend"]]
    ok <- okY & !surv & stats::complete.cases(X) & is.finite(s)
    if (sum(ok) < min_years) next
    y <- s[ok]; Xo <- X[ok, , drop = FALSE]
    sdx <- apply(Xo, 2, stats::sd); use <- sdx > 1e-9 * pmax(1, abs(colMeans(Xo)))   # a constant predictor is left out
    if (!any(use)) next
    u <- setNames(rep(NA_real_, 4), vars); shr <- setNames(rep(0, 4), vars)
    f <- stats::lm.fit(cbind(1, Xo[, use, drop = FALSE]), y)
    u[use] <- f$coefficients[-1]
    L <- lmg(y, scale(Xo[, use, drop = FALSE])); shr[use] <- L$share
    tr <- trend_dec(s[ok], yrs[ok])
    # in-sample R2 rises with the number of predictors per year (expected p / (n - 1) without any relation:
    # 0.29 for four predictors and 15 years, 0.10 for 43); r2_adj takes that out
    res[[i]] <- data.frame(pix = px$pix[i], n_years = sum(ok), mean_sdd = mean(y), r2 = L$r2,
                           r2_adj = 1 - (1 - L$r2) * (sum(ok) - 1) / max(sum(ok) - sum(use) - 1, 1),
                           t(setNames(u * sdx, paste0("b_", vars))), t(setNames(u, paste0("u_", vars))),
                           t(setNames(shr, paste0("share_", vars))),
                           t(setNames(ifelse(use, u * drv_trend[i, ], 0), paste0("contrib_", vars))),
                           sdd_trend = tr[["trend"]])
  }
  out <- do.call(rbind, res)
  if (is.null(out) || nrow(out) < 30) {                       # a few pixels do not stand for a landscape
    msg("%s: climate controls of melt-out (%s) left out: %d pixels with %d %s (at least 30 needed)", ls$site_name, series,
        if (is.null(out)) 0L else nrow(out), min_years,
        if (series == "images") "years whose images bracket the melt" else "years with a melt-out")
    unlink(files)                                            # of an earlier run
    return(invisible(NULL))
  }
  r2 <- pmax(out$r2, 1e-9)
  out$winter_share <- (out$share_acc_snowfall + out$share_acc_temperature) / r2
  out$spring_share <- (out$share_melt_warmth + out$share_melt_radiation) / r2
  out$temperature_share <- (out$share_acc_temperature + out$share_melt_warmth) / r2
  out$precipitation_share <- out$share_acc_snowfall / r2
  out$radiation_share <- out$share_melt_radiation / r2
  out$explained_trend <- rowSums(out[, paste0("contrib_", vars)])
  ii <- match(out$pix, px$pix)
  out$mean_scd <- colMeans(SC, na.rm = TRUE)[ii]
  out$elevation <- px$elev[ii]; out$weight <- w[ii]; out$cluster <- px$cluster[ii]

  # relations across pixels
  P <- cbind(pixel_predictors(px)[ii, ], mean_scd = out$mean_scd)
  resp <- c("winter_share", "temperature_share", "explained_trend", "sdd_trend", paste0("contrib_", vars))
  rel <- do.call(rbind, lapply(resp, function(v) {
    r <- wls_std(out[[v]], as.matrix(P), out$weight, out$cluster)
    if (!is.null(r)) cbind(response = v, r)
  }))
  # quintile summaries
  bins <- do.call(rbind, lapply(c("mean_scd", "elevation"), function(by) {
    g <- quintile(out[[by]])
    do.call(rbind, lapply(sort(unique(g)), function(k) {
      j <- which(g == k); ww <- out$weight[j]; wm <- function(v) stats::weighted.mean(out[[v]][j], ww, na.rm = TRUE)
      data.frame(by = by, quintile = k, from = min(out[[by]][j]), to = max(out[[by]][j]), n_pixels = length(j),
                 r2 = wm("r2"), r2_adj = wm("r2_adj"), winter_share = wm("winter_share"), temperature_share = wm("temperature_share"),
                 precipitation_share = wm("precipitation_share"), radiation_share = wm("radiation_share"),
                 b_acc_snowfall = wm("b_acc_snowfall"), b_acc_temperature = wm("b_acc_temperature"),
                 b_melt_warmth = wm("b_melt_warmth"), b_melt_radiation = wm("b_melt_radiation"),
                 sdd_trend = wm("sdd_trend"), explained_trend = wm("explained_trend"),
                 contrib_acc_snowfall = wm("contrib_acc_snowfall"), contrib_acc_temperature = wm("contrib_acc_temperature"),
                 contrib_melt_warmth = wm("contrib_melt_warmth"), contrib_melt_radiation = wm("contrib_melt_radiation"))
    }))
  }))
  wm <- function(v) stats::weighted.mean(out[[v]], out$weight, na.rm = TRUE)
  summ <- data.frame(series = series, first = min(yrs), last = max(yrs), n_pixels = nrow(out),
                     r2 = wm("r2"), r2_adj = wm("r2_adj"), winter_share = wm("winter_share"), temperature_share = wm("temperature_share"),
                     precipitation_share = wm("precipitation_share"), radiation_share = wm("radiation_share"),
                     sdd_trend = wm("sdd_trend"), explained_trend = wm("explained_trend"),
                     t(sapply(vars, function(v) wm(paste0("contrib_", v)))) |> as.data.frame() |> stats::setNames(paste0("contrib_", vars)),
                     t(apply(drv_trend, 2, function(v) stats::weighted.mean(v, w, na.rm = TRUE))) |> as.data.frame() |>
                       stats::setNames(paste0("trend_", vars)))
  for (x in list(list(out, "pixels"), list(rel, "relations"), list(bins, "bins"), list(summ, "summary")))
    if (is.null(x[[1]])) unlink(files[[x[[2]]]]) else utils::write.csv(x[[1]], files[[x[[2]]]], row.names = FALSE)
  msg("%s: climate controls of melt-out (%s %d-%d, %d pixels): R2 %.2f (adjusted %.2f); winter share %.2f, temperature share %.2f; trend %+.1f d/decade, explained %+.1f",
      ls$site_name, series, min(yrs), max(yrs), nrow(out), summ$r2, summ$r2_adj, summ$winter_share, summ$temperature_share,
      summ$sdd_trend, summ$explained_trend)
  invisible(list(pixels = out, relations = rel, bins = bins, summary = summ))
}

# Melt-out from the images alone (table like read_annual()): the middle between the last snowy and the first
# snow-free image where they are at most max_bracket_days apart, NA elsewhere
image_melt <- function(ls) {
  f <- rfile(ls, "diagnostics", "reliability_pixel_years.csv.gz")
  b <- if (file.exists(f)) read_csv_any(f) else NULL
  if (is.null(b$melt_mid)) { assess_reliability(ls); b <- read_csv_any(rfile(ls, "diagnostics", "reliability_pixel_years.csv.gz")) }
  an <- read_csv_any(rfile(ls, "annual_recon.csv.gz"))[, c("pix", "hyear", "sdd", "onset", "scd")]
  k <- match(paste(an$pix, an$hyear), paste(b$pix, b$hyear))
  an$sdd <- ifelse(b$sdd_ok[k] %in% TRUE, b$melt_mid[k], NA_real_)
  an$onset <- ifelse(b$onset_ok[k] %in% TRUE, b$onset_mid[k], NA_real_)
  an
}

# ---- 3. downscaled daily weather ---------------------------------------------------------------------------

# daily top-of-atmosphere radiation on a horizontal surface (W m-2, daily mean) and the ratio of the
# daily direct-beam radiation on a slope to that on flat ground (no cast shadows), per pixel and day
solar_day <- function(lat_deg, doy) {
  lat <- lat_deg * pi / 180; dec <- solar_decl(doy)
  ws <- acos(pmin(1, pmax(-1, -tan(lat) * tan(dec))))
  dr <- 1 + 0.033 * cos(2 * pi * doy / 365)
  1367 / pi * dr * (ws * sin(lat) * sin(dec) + cos(lat) * cos(dec) * sin(ws))
}
terrain_beam_ratio <- function(lat_deg, doy, slope, aspect) {
  lat <- lat_deg * pi / 180; dec <- solar_decl(doy)
  num <- 0; den <- 0
  for (h in seq(0.25, 23.75, by = 0.5)) {
    H <- (h - 12) * 15 * pi / 180
    s_el <- sin(lat) * sin(dec) + cos(lat) * cos(dec) * cos(H)
    if (s_el <= sin(1 * pi / 180)) next
    az <- atan2(-sin(H), tan(dec) * cos(lat) - sin(lat) * cos(H))     # from north, clockwise
    zen <- acos(s_el)
    cos_i <- cos(slope) * s_el + sin(slope) * sin(zen) * cos(az - aspect)
    tau <- 0.7^((1 / s_el)^0.678)
    num <- num + tau * pmax(cos_i, 0); den <- den + tau * s_el
  }
  if (den <= 0) return(rep(1, length(slope)))
  pmin(num / den, 4)
}
# diffuse share of daily radiation from the clearness index (daily relation of Erbs et al. 1982, which has
# one curve for short days, sunset hour angle below 81.4 degrees, and one for longer days)
diffuse_share <- function(kt, lat_deg, doy) {
  kt <- pmin(pmax(kt, 0), 1)
  ws <- acos(pmin(1, pmax(-1, -tan(lat_deg * pi / 180) * tan(solar_decl(doy)))))
  short <- ifelse(kt < 0.715, 1 - 0.2727 * kt + 2.4495 * kt^2 - 11.9514 * kt^3 + 9.3879 * kt^4, 0.143)
  long <- ifelse(kt < 0.722, 1 + 0.2832 * kt - 2.5557 * kt^2 + 0.8448 * kt^3, 0.175)
  ifelse(ws < 81.4 * pi / 180, short, long)
}

#' Daily air temperature and shortwave radiation at 30 m
#'
#' Downscales the landscape's daily weather (ERA5-Land at the reference elevation) to the 30 m grid:
#' temperature with the lapse rate of the settings (`weather$lapse_rate`, -6.5 degC per km) from the
#' reference elevation; shortwave radiation split into diffuse and direct beam by a daily
#' clearness-index relation, the beam scaled by the slope's daily clear-sky beam relative to flat
#' ground (slope and aspect, without cast shadows or sky view), the diffuse part unchanged. Inversions and
#' cold-air pooling are not represented.
#'
#' Computed on demand, not stored: give the dates (or a period and a summary).
#'
#' @param ls A landscape after [fit_snow_model()].
#' @param dates Dates (Date) of the daily layers, or a `c(first, last)` period with `fun`.
#' @param fun NULL (one layer per date) or `"mean"`/`"sum"` over the dates: one layer per variable.
#' @param vars `"T"` and/or `"SW"`.
#' @param filename Optional file to write (GeoTIFF, compressed).
#' @return A SpatRaster (T in degC, SW in W m-2 daily mean; layers named `<var>_<date>` or `<var>_<fun>`).
#' @export
downscale_weather <- function(ls, dates, fun = NULL, vars = c("T", "SW"), filename = NULL) {
  check_landscape(ls)
  kit <- readRDS(lpath(ls, "model", "kit.rds"))
  d <- kit$weather_daily
  dates <- as.Date(dates)
  if (!is.null(fun) && length(dates) == 2) dates <- seq(dates[1], dates[2], by = "day")
  d <- d[d$date %in% dates, ]
  if (!nrow(d)) stop("No weather on these dates")
  sv <- terra::rast(ls$snow_vars); elev <- sv$elevation
  ter <- terra::terrain(elev, v = c("slope", "aspect"), unit = "radians")
  z <- terra::values(elev, mat = FALSE); sl <- terra::values(ter$slope, mat = FALSE); as <- terra::values(ter$aspect, mat = FALSE)
  sl[is.na(sl)] <- 0; as[is.na(as)] <- 0
  out <- list()
  doy <- as.integer(format(d$date, "%j"))
  if ("T" %in% vars) {
    off <- kit$weather_settings$lapse_rate * (z - kit$z_ref)
    if (is.null(fun)) for (k in seq_len(nrow(d))) out[[paste0("T_", d$date[k])]] <- off + d$T[k]
    else out[[paste0("T_", fun)]] <- off + (if (fun == "mean") mean(d$T) else sum(d$T))
  }
  if ("SW" %in% vars) {
    kd <- diffuse_share(d$SW / pmax(solar_day(kit$lat, doy), 1), kit$lat, doy)
    acc <- 0
    for (k in seq_len(nrow(d))) {
      v <- d$SW[k] * (kd[k] + (1 - kd[k]) * terrain_beam_ratio(kit$lat, doy[k], sl, as))
      if (is.null(fun)) out[[paste0("SW_", d$date[k])]] <- v else acc <- acc + v
    }
    if (!is.null(fun)) out[[paste0("SW_", fun)]] <- if (fun == "mean") acc / nrow(d) else acc
  }
  r <- terra::rast(lapply(out, function(v) terra::rast(elev, vals = v)))
  names(r) <- names(out)
  r <- terra::mask(r, elev)
  if (!is.null(filename)) terra::writeRaster(r, filename, overwrite = TRUE, gdal = c("COMPRESS=DEFLATE", "PREDICTOR=3"))
  r
}

# ---- 4. thermal exposure -------------------------------------------------------------------------------------

#' Heat and radiation of the snow-free period, and how earlier melt changes them
#'
#' Per pixel and hydrological year, with the daily weather downscaled to the pixel (see
#' [downscale_weather()]) and the daily snow probability `p`:
#' * `gdd_free`: degree days above 0 degC on snow-free days, `sum((1 - p) * max(T, 0))`;
#' * `gdd_all`: all degree days above 0 degC (snow or not);
#' * `sw_free`: shortwave radiation reaching snow-free ground (MJ m-2), `sum((1 - p) * SW)`;
#' * `free_days`: snow-free days.
#'
#' The trend of `gdd_free` (and `sw_free`) is split into a **climate part** (the trend with the pixel's
#' mean snow calendar held fixed: warmer days on the days that are usually snow-free), a **snow part**
#' (the trend with the pixel's mean daily climate held fixed: more or fewer of the usual warm days snow-free
#' because of earlier or later melt and later or earlier onset) and their **interaction** (the rest: e.g.
#' days that became snow-free while they also warmed). The snow part is the warming exposure added (or
#' removed) by the change of the snow itself; pixels whose melt advanced most gain most.
#'
#' Summaries are design-weighted over the landscape and by quintiles of mean snow-cover duration and
#' elevation.
#'
#' @param ls A landscape after [reconstruct_snow()].
#' @param series `"recon"` (image-anchored years) or `"model"` (all hindcast years; [model_daily()] is run
#'   if needed).
#' @param period Optional `c(first, last)` hydrological years.
#' @return A list (`annual`, `pixels`, `bins`, `summary`), invisibly; CSV in `results/`
#'   (`exposure_annual_<series>.csv.gz`, `exposure_pixels_<series>.csv`, `exposure_bins_<series>.csv`,
#'   `exposure_summary_<series>.csv`).
#' @export
thermal_exposure <- function(ls, series = c("recon", "model"), period = NULL) {
  check_landscape(ls); series <- match.arg(series)
  if (series == "model" && !model_reliable(ls, "scd")) {
    msg("%s: thermal exposure of the model series left out: the daily model is not reliable here", ls$site_name)
    return(invisible(NULL))
  }
  if (series == "model" && !length(daily_years(ls, "model"))) ls <- model_daily(ls)
  yrs <- daily_years(ls, series)
  if (!length(yrs)) stop("No daily ", series, " probabilities stored: run reconstruct_snow() (recon) or model_daily()")
  if (!is.null(period)) yrs <- yrs[yrs >= period[1] & yrs <= period[2]]
  rel <- read_reliability(ls)
  if (series == "recon" && !is.null(rel) && !model_reliable(ls, "scd")) {      # only the well-observed years
    yrs <- yrs[yrs %in% rel$years$hyear[rel$years$scd_ok]]
    if (length(yrs) < 3) { msg("%s: thermal exposure left out: too few well-observed years", ls$site_name); return(invisible(NULL)) }
  }
  kit <- readRDS(lpath(ls, "model", "kit.rds"))
  hs <- kit$hydro_start_month
  px <- read_pixels(ls); w <- design_weights(px); n <- nrow(px)
  aspect <- atan2(px$eastness, px$northness) %% (2 * pi)
  wd <- kit$weather_daily
  lapse <- kit$weather_settings$lapse_rate
  Rb <- vapply(1:366, function(d) terrain_beam_ratio(kit$lat, d, px$slope, aspect), numeric(n))   # pixel x day of year
  # one year's pixel weather (degree days, radiation in MJ m-2) and snow-free share, days 1-365
  year_data <- function(y) {
    P <- read_daily(ls, series, y)
    dt <- hy_dates(y, hs, 365)
    dd <- wd[match(dt, wd$date), ]
    if (anyNA(dd$T)) return(NULL)
    doy <- as.integer(format(dt, "%j"))
    G <- pmax(outer(lapse * (px$elev - kit$z_ref), dd$T, `+`), 0)
    kd <- diffuse_share(dd$SW / pmax(solar_day(kit$lat, doy), 1), kit$lat, doy)
    R <- sweep(sweep(Rb[, doy, drop = FALSE], 2, 1 - kd, `*`), 2, kd, `+`)
    R <- sweep(R, 2, dd$SW * 0.0864, `*`)
    list(G = G, R = R, F = 1 - P[, 1:365])
  }
  # pass 1: yearly sums and the day-by-day climatology
  ok <- logical(length(yrs)); Gm <- 0; Rm <- 0; Fm <- 0
  gdd_free <- gdd_all <- sw_free <- free_days <- matrix(NA_real_, n, length(yrs))
  for (k in seq_along(yrs)) {
    yd <- year_data(yrs[k]); if (is.null(yd)) next
    ok[k] <- TRUE
    gdd_free[, k] <- rowSums(yd$F * yd$G); gdd_all[, k] <- rowSums(yd$G)
    sw_free[, k] <- rowSums(yd$F * yd$R); free_days[, k] <- rowSums(yd$F)
    Gm <- Gm + yd$G; Rm <- Rm + yd$R; Fm <- Fm + yd$F
  }
  yrs <- yrs[ok]; nY <- length(yrs)
  if (nY < 8) {
    msg("%s: thermal exposure (%s) left out: %d years with weather and snow (at least 8 needed)", ls$site_name, series, nY)
    unlink(file.path(analysis_dir(ls), paste0("exposure_", c("annual", "pixels", "bins", "summary"), "_", series, c(".csv.gz", ".csv", ".csv", ".csv"))))
    return(invisible(NULL))
  }
  gdd_free <- gdd_free[, ok, drop = FALSE]; gdd_all <- gdd_all[, ok, drop = FALSE]
  sw_free <- sw_free[, ok, drop = FALSE]; free_days <- free_days[, ok, drop = FALSE]
  Gm <- Gm / nY; Rm <- Rm / nY; Fm <- Fm / nY
  # pass 2: the climate part (mean snow calendar, the year's weather) and the snow part (the year's snow,
  # mean weather)
  pg <- list(clim = matrix(NA_real_, n, nY), snow = matrix(NA_real_, n, nY)); pr <- pg
  for (k in seq_len(nY)) {
    yd <- year_data(yrs[k])
    pg$clim[, k] <- rowSums(Fm * yd$G); pg$snow[, k] <- rowSums(yd$F * Gm)
    pr$clim[, k] <- rowSums(Fm * yd$R); pr$snow[, k] <- rowSums(yd$F * Rm)
  }
  tr <- function(M) { r <- ols_trend(t(M), yrs); 10 * r$slope }
  se <- function(M) { r <- ols_trend(t(M), yrs); 10 * r$se }
  annual <- data.frame(pix = rep(px$pix, nY), hyear = rep(yrs, each = n),
                       gdd_free = round(as.vector(gdd_free), 1), gdd_all = round(as.vector(gdd_all), 1),
                       sw_free = round(as.vector(sw_free), 1), free_days = round(as.vector(free_days), 1))
  pix <- data.frame(pix = px$pix, elevation = px$elev, weight = w, cluster = px$cluster,
                    mean_free_days = rowMeans(free_days), mean_gdd_free = rowMeans(gdd_free), mean_gdd_all = rowMeans(gdd_all),
                    mean_sw_free = rowMeans(sw_free),
                    trend_free_days = tr(free_days), trend_gdd_all = tr(gdd_all),
                    trend_gdd_free = tr(gdd_free), se_gdd_free = se(gdd_free),
                    gdd_free_climate = tr(pg$clim), gdd_free_snow = tr(pg$snow),
                    trend_sw_free = tr(sw_free), sw_free_climate = tr(pr$clim), sw_free_snow = tr(pr$snow))
  pix$gdd_free_interaction <- pix$trend_gdd_free - pix$gdd_free_climate - pix$gdd_free_snow
  pix$sw_free_interaction <- pix$trend_sw_free - pix$sw_free_climate - pix$sw_free_snow
  pix$mean_scd <- 365 - pix$mean_free_days
  cols <- c("mean_free_days", "mean_gdd_free", "trend_free_days", "trend_gdd_all", "trend_gdd_free", "gdd_free_climate",
            "gdd_free_snow", "gdd_free_interaction", "mean_sw_free", "trend_sw_free", "sw_free_climate", "sw_free_snow",
            "sw_free_interaction")
  bins <- do.call(rbind, lapply(c("mean_scd", "elevation"), function(by) {
    g <- quintile(pix[[by]])
    do.call(rbind, lapply(sort(unique(g)), function(k) {
      j <- which(g == k)
      cbind(data.frame(by = by, quintile = k, from = min(pix[[by]][j]), to = max(pix[[by]][j]), n_pixels = length(j)),
            as.data.frame(t(vapply(cols, function(v) stats::weighted.mean(pix[[v]][j], pix$weight[j], na.rm = TRUE), 0))))
    }))
  }))
  summ <- cbind(data.frame(series = series, first = min(yrs), last = max(yrs), n_years = nY),
                as.data.frame(t(vapply(cols, function(v) stats::weighted.mean(pix[[v]], w, na.rm = TRUE), 0))))
  # does the snow part grow with earlier melt? slope across pixels of the snow part on the trend of snow-free days
  summ$snow_part_per_free_day <- stats::coef(stats::lm(gdd_free_snow ~ trend_free_days, data = pix, weights = weight))[[2]]
  d <- analysis_dir(ls)
  write_csv_gz(annual, file.path(d, sprintf("exposure_annual_%s.csv.gz", series)))
  utils::write.csv(pix, file.path(d, sprintf("exposure_pixels_%s.csv", series)), row.names = FALSE)
  utils::write.csv(bins, file.path(d, sprintf("exposure_bins_%s.csv", series)), row.names = FALSE)
  utils::write.csv(summ, file.path(d, sprintf("exposure_summary_%s.csv", series)), row.names = FALSE)
  msg("%s: thermal exposure (%s %d-%d): snow-free degree days %.0f, trend %+.1f per decade = climate %+.1f + snow %+.1f + interaction %+.1f",
      ls$site_name, series, min(yrs), max(yrs), summ$mean_gdd_free, summ$trend_gdd_free, summ$gdd_free_climate,
      summ$gdd_free_snow, summ$gdd_free_interaction)
  invisible(list(annual = annual, pixels = pix, bins = bins, summary = summ))
}
