#' Trends of melt-out, onset and snow-day sum at the sampled pixels
#'
#' Least-squares trends (days per decade) per pixel, with standard errors that allow for lag-1
#' autocorrelation of the residuals (one value per landscape, series and metric, estimated from all pixels
#' with its small-sample bias undone, as in the ruska package; the interval and z of the Theil-Sen slope
#' are widened by the same factor), and beside them the robust Theil-Sen slope (median of all pairwise
#' slopes between years; days per decade) with its 95 % rank interval and the Mann-Kendall z: a few
#' unusual years barely move it, so where the two differ, single years drive the least-squares trend.
#' Melt-out of snow that survives the summer is recorded as 367 (a ceiling; the Sen slope treats it
#' as a value).
#'
#' **Persistent snow.** Each pixel gets a persistence class from the share of years in the period in
#' which its snow survived the summer (thresholds: setting `trends$persistence`):
#'
#' | Class | Snow survives in | Trends given |
#' |---|---|---|
#' | `seasonal` | no year | melt-out, onset, snow days |
#' | `occasional` | up to 20 % | melt-out as a censored (Tobit) regression, onset, snow days, survival |
#' | `frequent` | 20-80 % | snow days, survival |
#' | `perennial` | 80 % or more | survival |
#'
#' A melt-out date that is missing in many years is no basis for a trend, and onset is then mostly the
#' day the hydrological year begins; so those trends are left out (`NA`, with `_usable` FALSE) where
#' the class says so.
#'
#' **Years without snow.** Where no lasting snow season forms in some years, melt-out and onset are
#' undefined in those years, and their trends would rest on the snowy years alone (and so differ in
#' meaning from those of other pixels and landscapes). They are left out (`_usable` FALSE) where the
#' share of such years (`absent_<series>_share`) exceeds the setting `trends$max_absent` (default 0).
#' The snow-day trend stays: a year without snow counts as few or no snow days, not as missing.
#' `trend_flag_<series>` sums it up per pixel: 0 comparable timing trends, 1 no lasting snow in some
#' years, 2 occasional summer survival (censored melt-out trend), 3 frequent or perennial snow.
#' Where the snow comes and goes over the winter, melt-out and onset are defined but weak measures;
#' see [snow_continuity()]. The survival trend is a logistic regression of the yearly survival (0/1) on the
#' year, given as the change of the survival probability in percentage points per decade (average
#' marginal effect) with its p-value.
#'
#' Series and default periods:
#' * `model`: the model-only series over all hindcast years (consistent through time, not anchored to
#'   the images);
#' * `recon`: the image-anchored reconstruction over the years with observations;
#' * `combined`: the reconstruction, extended back with the offset-adjusted model series (see
#'   [read_annual()]), over all hindcast years.
#'
#' @param ls A landscape after [reconstruct_snow()].
#' @param periods Optional named list of `c(first, last)` hydrological years per series, e.g.
#'   `list(combined = c(1976, 2026))`; series not named keep their full period.
#' @return The landscape, invisibly; `results/pixel_trends.csv`: one row per pixel, and per
#'   series and metric the mean, the trend and its standard error (days per decade), the Theil-Sen
#'   slope (`_sen`, days per decade) with its 95 % interval (`_sen_lo`, `_sen_hi`) and the Mann-Kendall
#'   z (`_mk_z`), and whether it is
#'   usable for the pixel's persistence class, for melt-out also the method (`ols`, `censored`,
#'   `persistent`, `failed`); per series the survival share, the persistence class and the survival
#'   trend (`survive_<series>_trend`, percentage points per decade, and `_p`).
#' @export
snow_trends <- function(ls, periods = NULL) {
  check_landscape(ls)
  pixels <- read_pixels(ls)
  info <- ls$detected$info
  src <- list(model = read_annual(ls, "model"), recon = read_annual(ls, "recon"), combined = read_annual(ls, "combined"))
  ll <- sf::st_coordinates(sf::st_transform(sf::st_as_sf(pixels[, c("x", "y")], coords = c("x", "y"), crs = info$crs), 4326))
  out <- data.frame(pix = pixels$pix, x = pixels$x, y = pixels$y, lon = ll[, 1], lat = ll[, 2],
                    elev = pixels$elev, design_w = pixels$design_w)
  # the years that have values (assess_reliability() may have left some out)
  per_all <- utils::modifyList(lapply(src, function(d) {
    k <- is.finite(d$scd) | is.finite(d$sdd); range(d$hyear[if (any(k)) k else TRUE]) }), periods %||% list())
  thr <- ls$settings$trends$persistence %||% c(frequent = 0.2, perennial = 0.8)
  for (pn in names(src)) {
    per <- per_all[[pn]]
    d <- src[[pn]]; d <- d[d$hyear >= per[1] & d$hyear <= per[2], ]
    yrs <- sort(unique(d$hyear))
    mat <- function(v) {
      M <- matrix(NA_real_, length(yrs), nrow(pixels))
      M[cbind(match(d$hyear, yrs), match(d$pix, pixels$pix))] <- if (v %in% c("sdd", "onset")) pmin(d[[v]], 367) else d[[v]]
      M
    }
    S <- mat("sdd")
    C <- mat("scd")
    # survival per year with data: a year without a lasting snow season (melt-out NA) is a year the snow
    # did not survive, not a missing year; a pixel with no such season in any year is seasonal (share 0)
    # and flagged by its absent share below, not left without a class
    Z <- S >= 367 & !is.na(S); Z[is.na(C)] <- NA
    nobs <- colSums(!is.na(C))
    share <- ifelse(nobs > 0, colSums(Z, na.rm = TRUE) / pmax(nobs, 1), NA_real_)
    cls <- persistence_class(share, thr)
    sv <- survival_trend(Z, yrs, which(cls != "seasonal"))
    no_sdd <- all(is.na(S))                 # melt-out left out (assess_reliability()): no survival either
    out[[paste0("survive_", pn, "_share")]] <- if (no_sdd) NA_real_ else share
    out[[paste0("persistence_", pn)]] <- cls
    out[[paste0("survive_", pn, "_trend")]] <- if (no_sdd) NA_real_ else 100 * 10 * sv$ame
    out[[paste0("survive_", pn, "_p")]] <- if (no_sdd) NA_real_ else sv$p
    usable <- trend_usable(cls)
    # years without a lasting snow season (melt-out and onset undefined, snow days still counted):
    # timing trends would rest on the snowy years only, so they are left out where there are any
    absent <- colSums(is.na(S) & !is.na(C)) / pmax(colSums(!is.na(C)), 1)
    out[[paste0("absent_", pn, "_share")]] <- absent
    out[[paste0("trend_flag_", pn)]] <- trend_flag(cls, absent, ls$settings$trends$max_absent %||% 0)
    regular <- absent <= (ls$settings$trends$max_absent %||% 0)
    usable$sdd <- usable$sdd & regular; usable$onset <- usable$onset & regular
    for (v in c("sdd", "onset", "scd")) {
      M <- if (v == "sdd") S else mat(v)
      tr <- if (v == "sdd") censored_trend(M, yrs, max_cens = thr[["frequent"]]) else ols_trend(M, yrs)
      nm <- paste0(v, "_", pn)
      ok <- usable[[v]]
      out[[paste0(nm, "_mean")]]   <- ifelse(ok, colMeans(M, na.rm = TRUE), NA_real_)
      out[[paste0(nm, "_trend")]]  <- ifelse(ok, 10 * tr$slope, NA_real_)
      out[[paste0(nm, "_se")]]     <- ifelse(ok, 10 * tr$se, NA_real_)
      out[[paste0(nm, "_usable")]] <- ok
      sn <- sen_trend(M, yrs, ac = tr$ac)
      out[[paste0(nm, "_sen")]]    <- ifelse(ok, 10 * sn$slope, NA_real_)
      out[[paste0(nm, "_sen_lo")]] <- ifelse(ok, 10 * sn$lo, NA_real_)
      out[[paste0(nm, "_sen_hi")]] <- ifelse(ok, 10 * sn$hi, NA_real_)
      out[[paste0(nm, "_mk_z")]]   <- ifelse(ok, sn$mk_z, NA_real_)
      if (v == "sdd") out[[paste0(nm, "_method")]] <- ifelse(ok, tr$method, "persistent")
    }
    wm <- function(v) { x <- out[[v]]; if (!any(is.finite(x))) return("left out")
      sprintf("%+.2f", stats::weighted.mean(x, out$design_w, na.rm = TRUE)) }
    if (all(is.na(C)) && no_sdd) msg("%s: left out (assess_reliability())", pn) else
      msg("%s %d-%d: mean trend melt-out %s, onset %s, snow days %s d/decade", pn, min(yrs), max(yrs),
          wm(paste0("sdd_", pn, "_trend")), wm(paste0("onset_", pn, "_trend")), wm(paste0("scd_", pn, "_trend")))
    tab <- table(cls)
    if (any(cls != "seasonal", na.rm = TRUE))
      msg("  persistence: %s", paste(sprintf("%s %d", names(tab), as.integer(tab)), collapse = ", "))
  }
  utils::write.csv(out, rpath(ls, "pixel_trends.csv"), row.names = FALSE)
  invisible(mark_done(ls, "trends", periods = per_all))
}

# vectorised OLS trends for each column of Y [years x units], SE allowing for lag-1 autocorrelation of the
# yearly residuals (good and bad years come in runs). The autocorrelation is estimated as in ruska
# (pooled_ac1()): with the small-sample bias of residuals around a fitted line undone (Kendall 1954:
# -(2 + 4 rho) / n; uncorrected, 43 years with rho 0.35 gave 95 % intervals that held the truth in 91 %
# of simulated series, corrected 93 %), never negative, at most max_rho, and with `pool` as one value for
# all units (the pixels of a landscape share the weather of a year; 40 years of one pixel cannot tell it).
# A pair of years with a gap in it counts as 0 in the sum: gaps lower the value, as they lower the effect of the
# autocorrelation on a trend (simulated, 40 % of the years missing: intervals hold 93-95 %).
# Returns the slope, its SE, the years n and the autocorrelation used (ac, per unit).
ols_trend <- function(Y, t, pool = ncol(Y) >= 20, max_rho = 0.7) {
  M  <- !is.na(Y); Y0 <- Y; Y0[!M] <- 0
  n  <- colSums(M)
  tm <- colSums(M * t) / n; ym <- colSums(Y0) / n
  TC <- (t - matrix(tm, length(t), ncol(Y), byrow = TRUE)) * M
  YC <- (Y0 - matrix(ym, nrow(Y), ncol(Y), byrow = TRUE)) * M
  sxx <- colSums(TC^2)
  slope <- colSums(TC * YC) / sxx
  R <- (YC - TC * matrix(slope, nrow(Y), ncol(Y), byrow = TRUE)) * M
  s2 <- colSums(R^2) / pmax(n - 2, 1)
  bad <- n < 8 | sxx <= 0
  num <- colSums(R[-1, , drop = FALSE] * R[-nrow(R), , drop = FALSE]); den <- colSums(R^2)
  use <- !bad & is.finite(num) & is.finite(den) & den > 0
  if (pool && any(use)) {
    r1 <- rep(sum(num[use]) / sum(den[use]), ncol(Y)); nn <- rep(mean(n[use]), ncol(Y))
  } else {
    r1 <- num / pmax(den, 1e-12); nn <- n
  }
  r1 <- pmin(pmax(r1 + (2 + 4 * r1) / pmax(nn, 3), 0), max_rho)
  r1[!is.finite(r1)] <- 0
  se <- sqrt(s2 / sxx * (1 + r1) / (1 - r1))
  slope[bad] <- NA; se[bad] <- NA
  list(slope = slope, se = se, n = n, ac = r1)
}

# melt-out trend with right-censoring at the ceiling (Tobit) where some years are censored. Warnings of
# the fit are not failures: a fit fails only on an error, no convergence or a non-finite estimate. The standard
# errors of these pixels allow for runs of years like those of the others (ols_trend()$ac).
censored_trend <- function(M, t, ceiling = 367, max_cens = 0.5) {
  M <- pmin(M, ceiling)
  ols <- ols_trend(M, t)
  slope <- ols$slope; se <- ols$se
  method <- ifelse(is.na(slope), NA_character_, "ols")
  cen <- colSums(M >= ceiling, na.rm = TRUE); n <- colSums(!is.na(M))
  for (j in which(cen > 0)) {
    if (cen[j] / n[j] > max_cens) { slope[j] <- NA; se[j] <- NA; method[j] <- "persistent"; next }
    y <- M[, j]; ok <- !is.na(y)
    f <- tryCatch(suppressWarnings(survival::survreg(survival::Surv(y[ok], y[ok] < ceiling) ~ t[ok], dist = "gaussian",
                                                     control = survival::survreg.control(maxiter = 50))),
                  error = function(e) NULL)
    b <- if (is.null(f)) NA_real_ else stats::coef(f)[[2]]
    v <- if (is.null(f)) NA_real_ else tryCatch(stats::vcov(f)[2, 2], error = function(e) NA_real_)
    if (is.null(f) || f$iter[1] >= 50 || !is.finite(b) || !is.finite(v) || v <= 0) {
      slope[j] <- NA; se[j] <- NA; method[j] <- "failed"; next
    }
    slope[j] <- b; se[j] <- sqrt(v * (1 + ols$ac[j]) / (1 - ols$ac[j])); method[j] <- "censored"
  }
  list(slope = slope, se = se, method = method, censored_share = cen / pmax(n, 1), ac = ols$ac)
}

# persistence class from the share of years the snow survived
persistence_class <- function(share, thr) {
  factor(ifelse(is.na(share), NA,
         ifelse(share <= 0, "seasonal",
         ifelse(share <= thr[["frequent"]], "occasional",
         ifelse(share < thr[["perennial"]], "frequent", "perennial")))),
         levels = c("seasonal", "occasional", "frequent", "perennial"))
}

# which trends are given for each persistence class
trend_usable <- function(cls) {
  cl <- as.character(cls)
  list(sdd = cl %in% c("seasonal", "occasional"),
       onset = cl %in% c("seasonal", "occasional"),
       scd = cl %in% c("seasonal", "occasional", "frequent"))
}

# Logistic trend of survival (0/1 matrix [years x units]) for the units in idx: the average marginal
# effect on the survival probability per year and the Wald p-value of the slope. Units where the snow
# survived in every year or in none get 0 and p = NA; a separated fit gets NA.
survival_trend <- function(Z, t, idx) {
  ame <- rep(NA_real_, ncol(Z)); p <- ame
  ame[setdiff(seq_len(ncol(Z)), idx)] <- 0
  tc <- (t - mean(t)) / 10
  for (j in idx) {
    z <- Z[, j]; ok <- !is.na(z)
    if (sum(ok) < 8) next
    if (all(z[ok]) || !any(z[ok])) { ame[j] <- 0; next }
    f <- tryCatch(suppressWarnings(stats::glm.fit(cbind(1, tc[ok]), as.numeric(z[ok]), family = stats::binomial())),
                  error = function(e) NULL)
    if (is.null(f) || !f$converged || f$boundary) next
    b <- f$coefficients[2]
    V <- tryCatch(chol2inv(f$qr$qr[1:2, 1:2, drop = FALSE]), error = function(e) NULL)
    if (is.null(V) || !is.finite(b) || abs(b) > 10) next
    pr <- f$fitted.values
    ame[j] <- b * mean(pr * (1 - pr)) / 10
    p[j] <- 2 * stats::pnorm(-abs(b / sqrt(V[2, 2])))
  }
  list(ame = ame, p = p)
}
