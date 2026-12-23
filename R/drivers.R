# Driver analyses: the fitted daily model run with modified weather ---------------------------------------
#
# The engine (model_rerun) runs the full daily model of fit_snow_model() over the hindcast years with a
# given daily landscape weather series (date, T, P, SW at the reference elevation): the weather features
# and the pixel snowpacks are rebuilt from that series, the pixel climatology and the calibrated
# snowpack parameters are those of the fitted model. The same engine will serve projections with
# climate-model weather.

# hydrological years of a daily series that have spun-up weather and complete data
hindcast_years <- function(dates, hs, spinup) {
  y1 <- hydro_year(min(dates) + spinup, hs)
  if (hydro_start(y1, hs) - spinup < min(dates)) y1 <- y1 + 1L
  y2 <- hydro_year(max(dates), hs)
  if (hydro_start(y2 + 1L, hs) - 1 > max(dates)) y2 <- y2 - 1L
  c(y1, y2)
}

# what a rerun needs, read once
rerun_kit <- function(ls) {
  if (!requireNamespace("lightgbm", quietly = TRUE)) stop("the driver analyses need the lightgbm package")
  f <- lpath(ls, "model", "kit.rds")
  if (!file.exists(f)) stop("run fit_snow_model() first")
  kit <- readRDS(f)
  kit$model <- lightgbm::lgb.load(lpath(ls, "model", "gbm_full.txt"))
  kit$pixels <- read_pixels(ls)
  kit$ssn <- season_of(ls)
  kit
}

# annual metrics of every pixel and hindcast year (or the years given) for one weather series
model_rerun <- function(ls, kit, daily, years = NULL) {
  sw <- kit$weather_settings; hs <- kit$hydro_start_month
  W <- make_weather(daily, kit$bands, kit$z_ref, kit$lat, sw)
  px <- kit$pixels
  pb <- pixel_bucket(W$raw$snowf, W$raw$abl %||% W$raw$pdd, px$band, kit$bucket_full$m, kit$bucket_full$f)
  hy <- hindcast_years(daily$date, hs, sw$spinup_days)
  years <- years %||% seq(hy[1], hy[2])
  years <- years[years >= hy[1] & years <= hy[2]]
  s <- ls$settings
  out <- lapply(years, function(y) {
    E <- model_curve_year(y, W, px, kit$clim_full, pb, kit$model, hs, NA_integer_, NULL)
    a <- annual_metrics(stats::plogis(E), s$metrics$min_run_days, start_month = hs,
                        seasonal = kit$ssn$regime != "aseasonal")
    data.frame(pix = px$pix, hyear = y, sdd = pmin(a$sdd, 367), onset = a$onset, scd = a$scd)
  })
  do.call(rbind, out)
}

# calendar months counted from the first month of the hydrological year (k = 0: its first month)
hydro_months <- function(hs, k) ((hs - 1L + k) %% 12L) + 1L
month_of <- function(d) as.integer(format(d, "%m"))
dec_year <- function(d) as.numeric(format(d, "%Y")) + (as.integer(format(d, "%j")) - 0.5) / 365.25

# pixel x year matrix of one metric of a rerun
rerun_matrix <- function(a, v, yrs, pix) {
  M <- matrix(NA_real_, length(yrs), length(pix))
  M[cbind(match(a$hyear, yrs), match(a$pix, pix))] <- a[[v]]
  M
}

#' Sensitivity of the snow to spring-summer warmth and to winter precipitation
#'
#' Runs the fitted daily model three times over the hindcast years: with the ERA5-Land weather as it
#' was, with `dT` degrees added to the daily temperature in the spring and summer months, and with the
#' precipitation of the accumulation months raised by the fraction `dP`. Per pixel it gives the mean
#' responses of melt-out, onset and snow-day sum, and a control index: the share of the year-to-year
#' variation of melt-out that the pixel's sensitivities attribute to spring-summer warmth rather than to
#' winter precipitation,
#'
#' `control = eT / (eT + eP)`, `eT = |dSDD_warm| / dT * sd(T)`, `eP = |dSDD_wet| / dP * cv(P)`,
#'
#' with `sd(T)` the standard deviation across years of the mean temperature of the warming months and
#' `cv(P)` the coefficient of variation of the precipitation sum of the accumulation months. 0 means
#' melt-out governed by winter snowfall, 1 by spring-summer warmth.
#'
#' The runs use the full model of [fit_snow_model()] for every year (not the cross-fitted models and
#' not the image corrections), so the responses are those of the model. Melt-out of snow that survives
#' the summer counts as day 367.
#'
#' @param ls A landscape after [fit_snow_model()].
#' @param dT Warming in degrees C.
#' @param dP Relative change of precipitation (0.10 = +10 %).
#' @param t_months,p_months Calendar months of the warming and of the precipitation change. Defaults:
#'   months 7-12 of the hydrological year (March-August for a September start) and months 1-8
#'   (September-April).
#' @param period Optional `c(first, last)` hydrological years to average over (default: all).
#' @return A data frame per pixel (also written to `results/drivers/sensitivity.csv`), invisibly.
#' @export
snow_sensitivity <- function(ls, dT = 1, dP = 0.10, t_months = NULL, p_months = NULL, period = NULL) {
  check_landscape(ls)
  if (!model_reliable(ls, c("sdd", "scd"))) {
    msg("%s: snow_sensitivity() left out: the daily model is not reliable here (results/diagnostics/reliability.csv)", ls$site_name)
    return(invisible(NULL))
  }
  kit <- rerun_kit(ls)
  hs <- kit$hydro_start_month
  t_months <- t_months %||% hydro_months(hs, 6:11)
  p_months <- p_months %||% hydro_months(hs, 0:7)
  d0 <- kit$weather_daily
  hy <- hindcast_years(d0$date, hs, kit$weather_settings$spinup_days)
  yrs <- seq(max(hy[1], period[1] %||% hy[1]), min(hy[2], period[2] %||% hy[2]))
  dw <- d0; im <- month_of(dw$date) %in% t_months; dw$T[im] <- dw$T[im] + dT
  dp <- d0; im <- month_of(dp$date) %in% p_months; dp$P[im] <- dp$P[im] * (1 + dP)
  t0 <- Sys.time()
  msg("Sensitivity: 3 runs of %d years (base, %+.1f C in months %s, %+.0f %% precipitation in months %s)",
      length(yrs), dT, paste(t_months, collapse = ","), 100 * dP, paste(p_months, collapse = ","))
  runs <- list(base = model_rerun(ls, kit, d0, yrs))
  msg("  base run: %.1f min", as.numeric(difftime(Sys.time(), t0, units = "mins")))
  runs$warm <- model_rerun(ls, kit, dw, yrs)
  runs$wet  <- model_rerun(ls, kit, dp, yrs)
  px <- kit$pixels
  M <- function(r, v) rerun_matrix(runs[[r]], v, yrs, px$pix)
  out <- data.frame(pix = px$pix, x = px$x, y = px$y, elev = px$elev, design_w = px$design_w)
  for (v in c("sdd", "onset", "scd")) {
    B <- M("base", v)
    out[[paste0(v, "_base")]] <- colMeans(B)
    out[[paste0(v, "_warm")]] <- colMeans(M("warm", v) - B)
    out[[paste0(v, "_wet")]]  <- colMeans(M("wet", v) - B)
  }
  out$survive_share <- colMeans(M("base", "sdd") >= 367)
  # year-to-year variability of the drivers (landscape series)
  hyd <- hydro_year(d0$date, hs)
  sel <- hyd %in% yrs
  Tm <- tapply(d0$T[sel & month_of(d0$date) %in% t_months], hyd[sel & month_of(d0$date) %in% t_months], mean)
  Ps <- tapply(d0$P[sel & month_of(d0$date) %in% p_months], hyd[sel & month_of(d0$date) %in% p_months], sum)
  sdT <- stats::sd(Tm); cvP <- stats::sd(Ps) / mean(Ps)
  eT <- abs(out$sdd_warm) / dT * sdT; eP <- abs(out$sdd_wet) / dP * cvP
  out$control <- ifelse(eT + eP > 0, eT / (eT + eP), NA_real_)
  utils::write.csv(out, rpath(ls, "drivers", "sensitivity.csv"), row.names = FALSE)
  wm <- function(v) stats::weighted.mean(out[[v]], out$design_w, na.rm = TRUE)
  msg("  %+.1f C: melt-out %+.1f d, onset %+.1f d, snow days %+.1f d (landscape mean)", dT,
      wm("sdd_warm"), wm("onset_warm"), wm("scd_warm"))
  msg("  %+.0f %% precipitation: melt-out %+.1f d, onset %+.1f d, snow days %+.1f d", 100 * dP,
      wm("sdd_wet"), wm("onset_wet"), wm("scd_wet"))
  msg("  year-to-year SD of the warming-month temperature %.2f C, CV of the accumulation precipitation %.2f", sdT, cvP)
  q <- stats::quantile(out$control, c(0.1, 0.5, 0.9), na.rm = TRUE)
  msg("  control index (0 snowfall, 1 warmth): median %.2f (10-90 %%: %.2f-%.2f); %.1f min in all", q[2], q[1], q[3],
      as.numeric(difftime(Sys.time(), t0, units = "mins")))
  ls <- mark_done(ls, "sensitivity", dT = dT, dP = dP, t_months = t_months, p_months = p_months, years = range(yrs))
  invisible(out)
}

#' Attribution of the snow trends to temperature and precipitation trends
#'
#' Runs the fitted daily model over the hindcast with the weather as it was, with the temperature trend
#' of the period removed, with the precipitation trend removed, and with both removed. The trends are
#' estimated per calendar month over `period` (temperature: linear in the monthly mean; precipitation:
#' log-linear in the monthly sum) and removed from the daily series from the start of the period on,
#' so that the period keeps its year-to-year weather but not its drift. Per pixel, the differences of
#' the trends between the runs are the parts due to warming (`actual - no_T`) and to the changing
#' precipitation (`actual - no_P`); `no_TP` is what is left with both removed (radiation, and the
#' memory and non-linearity of the snow). Trends are in days per decade, melt-out as in [snow_trends()]
#' (censored where some years keep their snow); the persistence class of the actual run decides which
#' trends are given.
#'
#' As in [snow_sensitivity()], all runs use the full model of [fit_snow_model()], so `actual` is the
#' model's trend, which can differ from the image-anchored trend of [snow_trends()].
#'
#' @param ls A landscape after [fit_snow_model()].
#' @param period `c(first, last)` hydrological years.
#' @return A data frame per pixel (also written to `results/drivers/attribution_<first>_<last>.csv`), invisibly;
#'   the monthly weather trends are written to `results/drivers/weather_trends_<first>_<last>.csv`.
#' @export
attribute_trends <- function(ls, period = c(1976, 2026)) {
  check_landscape(ls)
  if (!model_reliable(ls, c("sdd", "onset", "scd"))) {
    msg("%s: attribute_trends() left out: the daily model is not reliable here (results/diagnostics/reliability.csv)", ls$site_name)
    return(invisible(NULL))
  }
  kit <- rerun_kit(ls)
  hs <- kit$hydro_start_month
  d0 <- kit$weather_daily
  hy <- hindcast_years(d0$date, hs, kit$weather_settings$spinup_days)
  period <- c(max(period[1], hy[1]), min(period[2], hy[2]))
  yrs <- seq(period[1], period[2])
  if (length(yrs) < 10) stop("the period needs at least 10 hydrological years within the hindcast")
  # monthly trends over the period
  in_p <- hydro_year(d0$date, hs) %in% yrs
  mo <- month_of(d0$date); cy <- as.integer(format(d0$date, "%Y"))
  wt <- do.call(rbind, lapply(1:12, function(m) {
    k <- in_p & mo == m
    Tm <- tapply(d0$T[k], cy[k], mean); Pm <- tapply(d0$P[k], cy[k], sum)
    yy <- as.numeric(names(Tm))
    bT <- stats::coef(stats::lm(Tm ~ yy))[[2]]
    bP <- stats::coef(stats::lm(log(Pm + 1) ~ yy))[[2]]
    data.frame(month = m, T_trend_per_decade = 10 * bT, P_trend_pct_per_decade = 100 * (exp(10 * bP) - 1))
  }))
  t_start <- dec_year(hydro_start(period[1], hs))
  dt <- pmax(dec_year(d0$date) - t_start, 0)
  dT_adj <- (wt$T_trend_per_decade / 10)[mo] * dt
  dP_fac <- exp(-log(1 + wt$P_trend_pct_per_decade / 100)[mo] / 10 * dt)
  dn <- list(actual = d0, no_T = d0, no_P = d0, no_TP = d0)
  dn$no_T$T <- d0$T - dT_adj; dn$no_TP$T <- d0$T - dT_adj
  dn$no_P$P <- d0$P * dP_fac; dn$no_TP$P <- d0$P * dP_fac
  t0 <- Sys.time()
  msg("Attribution %d-%d: 4 runs; weather trends: temperature %+.2f C/decade (annual mean), precipitation %+.1f %%/decade (mean of months)",
      period[1], period[2], mean(wt$T_trend_per_decade), mean(wt$P_trend_pct_per_decade))
  runs <- lapply(dn, function(d) model_rerun(ls, kit, d, yrs))
  px <- kit$pixels
  thr <- ls$settings$trends$persistence %||% c(frequent = 0.2, perennial = 0.8)
  S0 <- rerun_matrix(runs$actual, "sdd", yrs, px$pix)
  cls <- persistence_class(colMeans(S0 >= 367), thr)
  us <- trend_usable(cls)
  out <- data.frame(pix = px$pix, x = px$x, y = px$y, elev = px$elev, design_w = px$design_w, persistence = cls)
  for (v in c("sdd", "onset", "scd")) {
    tr <- vapply(names(runs), function(r) {
      M <- rerun_matrix(runs[[r]], v, yrs, px$pix)
      10 * (if (v == "sdd") censored_trend(M, yrs, max_cens = thr[["frequent"]])$slope else ols_trend(M, yrs)$slope)
    }, numeric(nrow(px)))
    tr[!us[[v]], ] <- NA
    for (r in names(runs)) out[[paste0(v, "_", r)]] <- tr[, r]
    out[[paste0(v, "_due_T")]] <- tr[, "actual"] - tr[, "no_T"]
    out[[paste0(v, "_due_P")]] <- tr[, "actual"] - tr[, "no_P"]
  }
  utils::write.csv(out, rpath(ls, "drivers", sprintf("attribution_%d_%d.csv", period[1], period[2])), row.names = FALSE)
  utils::write.csv(wt, rpath(ls, "drivers", sprintf("weather_trends_%d_%d.csv", period[1], period[2])), row.names = FALSE)
  wm <- function(v) stats::weighted.mean(out[[v]], out$design_w, na.rm = TRUE)
  for (v in c("sdd", "onset", "scd"))
    msg("  %-5s trend %+.2f d/decade: due to temperature %+.2f, to precipitation %+.2f; left with both removed %+.2f",
        v, wm(paste0(v, "_actual")), wm(paste0(v, "_due_T")), wm(paste0(v, "_due_P")), wm(paste0(v, "_no_TP")))
  msg("  %.1f min", as.numeric(difftime(Sys.time(), t0, units = "mins")))
  ls <- mark_done(ls, "attribution", period = period)
  invisible(out)
}

#' Year-to-year drivers of melt-out per pixel
#'
#' A transparent cross-check of [snow_sensitivity()] that does not use the daily model: per pixel, the
#' annual melt-out of a series of [read_annual()] is regressed on the pixel's winter snowfall and spring
#' warmth of the same year, both from the weather at the pixel's elevation band and in windows set by the
#' pixel's own mean melt-out day `m`: spring warmth is the positive degree-day sum of the `spring_days`
#' days before `m`, winter snowfall the snowfall from the start of the hydrological year to the start of
#' that window. Both are standardised per pixel, so the coefficients are days of melt-out per standard
#' deviation. Years in which the snow survived are right-censored (Tobit regression); pixels where it
#' survived in more than the `frequent` share of years (see [snow_trends()]) are left out.
#'
#' The per-pixel coefficients are then pooled as in a random-slope mixed model, by empirical Bayes: the
#' landscape mean and the between-pixel standard deviation of each coefficient, and per pixel the
#' coefficient shrunk towards the mean by its precision.
#'
#' @param ls A landscape after [reconstruct_snow()] (or [fit_snow_model()] with `series = "model"`).
#' @param series `"combined"`, `"recon"` or `"model"`.
#' @param period Optional `c(first, last)` hydrological years.
#' @param spring_days Length of the spring window in days.
#' @return A data frame per pixel (also written to `results/drivers/annual_drivers.csv`), invisibly, with the
#'   landscape summary as attribute `summary`.
#' @export
annual_drivers <- function(ls, series = "combined", period = NULL, spring_days = 60) {
  check_landscape(ls)
  f <- lpath(ls, "model", "kit.rds")
  if (!file.exists(f)) stop("run fit_snow_model() first")
  kit <- readRDS(f)
  hs <- kit$hydro_start_month
  px <- read_pixels(ls)
  an <- read_annual(ls, series)
  if (!any(is.finite(an$sdd))) {
    msg("%s: annual drivers of melt-out left out: no melt-out here (results/diagnostics/reliability.csv)", ls$site_name)
    return(invisible(NULL))
  }
  if (!is.null(period)) an <- an[an$hyear >= period[1] & an$hyear <= period[2], ]
  yrs <- sort(unique(an$hyear))
  W <- make_weather(kit$weather_daily, kit$bands, kit$z_ref, kit$lat, kit$weather_settings)
  cs_snow <- rbind(0, apply(W$raw$snowf, 2, cumsum)); cs_pdd <- rbind(0, apply(W$raw$pdd, 2, cumsum))
  S <- matrix(NA_real_, length(yrs), nrow(px))
  S[cbind(match(an$hyear, yrs), match(an$pix, px$pix))] <- pmin(an$sdd, 367)
  thr <- ls$settings$trends$persistence %||% c(frequent = 0.2, perennial = 0.8)
  share <- colMeans(S >= 367, na.rm = TRUE)
  start <- match(hydro_start(yrs, hs), W$dates)          # row of day 1 of each year
  keep_y <- !is.na(start) & start + 365 <= nrow(W$raw$snowf)
  res <- lapply(seq_len(nrow(px)), function(i) {
    y <- S[keep_y, i]; st <- start[keep_y]; b <- px$band[i]
    ok <- !is.na(y)
    if (sum(ok) < 10 || share[i] > thr[["frequent"]]) return(c(NA, NA, NA, NA, NA, NA))
    m <- round(mean(pmin(y[ok], 366)))
    w0 <- max(2, m - spring_days)
    snow <- cs_snow[st + w0 - 1, b] - cs_snow[st, b]              # days 1 .. w0-1
    pdd  <- cs_pdd[st + m - 1, b] - cs_pdd[st + w0 - 1, b]         # days w0 .. m-1
    z <- function(x) if (stats::sd(x[ok]) > 0) (x - mean(x[ok])) / stats::sd(x[ok]) else x * 0
    xs <- z(snow); xp <- z(pdd)
    cen <- y >= 367
    fit <- if (any(cen[ok])) {
      ff <- tryCatch(suppressWarnings(survival::survreg(survival::Surv(y[ok], !cen[ok]) ~ xs[ok] + xp[ok], dist = "gaussian")),
                     error = function(e) NULL)
      if (is.null(ff)) return(c(NA, NA, NA, NA, NA, m))
      list(b = stats::coef(ff)[2:3], se = sqrt(diag(stats::vcov(ff)))[2:3], r2 = NA)
    } else {
      ff <- stats::lm(y[ok] ~ xs[ok] + xp[ok])
      list(b = stats::coef(ff)[2:3], se = sqrt(diag(stats::vcov(ff)))[2:3], r2 = summary(ff)$r.squared)
    }
    c(fit$b, fit$se, fit$r2, m)
  })
  R <- do.call(rbind, res)
  out <- data.frame(pix = px$pix, x = px$x, y = px$y, elev = px$elev, design_w = px$design_w,
                    sdd_mean_day = R[, 6], b_snow = R[, 1], b_warmth = R[, 2], se_snow = R[, 3], se_warmth = R[, 4],
                    r2 = R[, 5])
  out$snow_share <- abs(out$b_snow) / (abs(out$b_snow) + abs(out$b_warmth))
  pool <- function(b, se, w) {
    k <- is.finite(b) & is.finite(se) & se > 0
    mu <- stats::weighted.mean(b[k], w[k])
    tau2 <- max(0, stats::weighted.mean((b[k] - mu)^2, w[k]) - stats::weighted.mean(se[k]^2, w[k]))
    shr <- rep(NA_real_, length(b)); shr[k] <- mu + tau2 / (tau2 + se[k]^2) * (b[k] - mu)
    list(mu = mu, se_mu = sqrt((tau2 + stats::weighted.mean(se[k]^2, w[k])) / sum(k)), tau = sqrt(tau2), shrunk = shr)
  }
  ps <- pool(out$b_snow, out$se_snow, out$design_w); pw <- pool(out$b_warmth, out$se_warmth, out$design_w)
  out$b_snow_pooled <- ps$shrunk; out$b_warmth_pooled <- pw$shrunk
  smry <- data.frame(term = c("winter snowfall", "spring warmth"), mean = c(ps$mu, pw$mu), se = c(ps$se_mu, pw$se_mu),
                     sd_between_pixels = c(ps$tau, pw$tau), n_pixels = sum(is.finite(out$b_snow)))
  attr(out, "summary") <- smry
  utils::write.csv(out, rpath(ls, "drivers", "annual_drivers.csv"), row.names = FALSE)
  msg("Annual drivers of melt-out (%s, %d-%d, %d pixels; days per SD):", series, min(yrs), max(yrs), smry$n_pixels[1])
  msg("  winter snowfall %+.1f (SE %.1f, SD between pixels %.1f); spring warmth %+.1f (SE %.1f, SD %.1f); median R2 %.2f",
      ps$mu, ps$se_mu, ps$tau, pw$mu, pw$se_mu, pw$tau, stats::median(out$r2, na.rm = TRUE))
  fs <- rfile(ls, "drivers", "sensitivity.csv")
  if (file.exists(fs)) {
    sen <- read_csv_any(fs)
    r <- suppressWarnings(stats::cor(1 - out$snow_share, sen$control[match(out$pix, sen$pix)], use = "complete.obs", method = "spearman"))
    msg("  rank correlation of the warmth share with the control index of snow_sensitivity(): %.2f", r)
  }
  invisible(out)
}
