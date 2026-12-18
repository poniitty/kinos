#' Trends of melt-out, onset and snow-day sum at the sampled pixels
#'
#' Least-squares trends (days per decade) per pixel, with standard errors that allow for lag-1
#' autocorrelation of the residuals. Melt-out of snow that survives the summer is recorded as 367 (a
#' ceiling); its trend is then a censored (Tobit) regression, and none is given where the snow survived
#' in more than half of the years.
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
#' @return The landscape, invisibly; `pixel_trends.csv` in its folder: one row per pixel, and per
#'   series and metric the mean, the trend and its standard error (days per decade), for melt-out also
#'   the method (`ols`, `censored`, `mostly survived`, `failed`).
#' @export
snow_trends <- function(ls, periods = NULL) {
  check_landscape(ls)
  pixels <- read_pixels(ls)
  info <- ls$detected$info
  src <- list(model = read_annual(ls, "model"), recon = read_annual(ls, "recon"), combined = read_annual(ls, "combined"))
  ll <- sf::st_coordinates(sf::st_transform(sf::st_as_sf(pixels[, c("x", "y")], coords = c("x", "y"), crs = info$crs), 4326))
  out <- data.frame(pix = pixels$pix, x = pixels$x, y = pixels$y, lon = ll[, 1], lat = ll[, 2],
                    elev = pixels$elev, design_w = pixels$design_w)
  per_all <- utils::modifyList(lapply(src, function(d) range(d$hyear)), periods %||% list())
  for (pn in names(src)) {
    per <- per_all[[pn]]
    d <- src[[pn]]; d <- d[d$hyear >= per[1] & d$hyear <= per[2], ]
    yrs <- sort(unique(d$hyear))
    for (v in c("sdd", "onset", "scd")) {
      M <- matrix(NA_real_, length(yrs), nrow(pixels))
      M[cbind(match(d$hyear, yrs), match(d$pix, pixels$pix))] <- if (v %in% c("sdd", "onset")) pmin(d[[v]], 367) else d[[v]]
      tr <- if (v == "sdd") censored_trend(M, yrs) else ols_trend(M, yrs)
      nm <- paste0(v, "_", pn)
      out[[paste0(nm, "_mean")]]  <- colMeans(M, na.rm = TRUE)
      out[[paste0(nm, "_trend")]] <- 10 * tr$slope
      out[[paste0(nm, "_se")]]    <- 10 * tr$se
      if (v == "sdd") out[[paste0(nm, "_method")]] <- tr$method
    }
    wm <- function(v) stats::weighted.mean(out[[v]], out$design_w, na.rm = TRUE)
    msg("%s %d-%d: mean trend melt-out %+.2f, onset %+.2f, snow days %+.2f d/decade", pn, min(yrs), max(yrs),
        wm(paste0("sdd_", pn, "_trend")), wm(paste0("onset_", pn, "_trend")), wm(paste0("scd_", pn, "_trend")))
  }
  utils::write.csv(out, lpath(ls, "pixel_trends.csv"), row.names = FALSE)
  invisible(mark_done(ls, "trends", periods = per_all))
}

# vectorised OLS trends for each column of Y [years x units], SE allowing for lag-1 autocorrelation
ols_trend <- function(Y, t) {
  M  <- !is.na(Y); Y0 <- Y; Y0[!M] <- 0
  n  <- colSums(M)
  tm <- colSums(M * t) / n; ym <- colSums(Y0) / n
  TC <- (t - matrix(tm, length(t), ncol(Y), byrow = TRUE)) * M
  YC <- (Y0 - matrix(ym, nrow(Y), ncol(Y), byrow = TRUE)) * M
  sxx <- colSums(TC^2)
  slope <- colSums(TC * YC) / sxx
  R <- (YC - TC * matrix(slope, nrow(Y), ncol(Y), byrow = TRUE)) * M
  s2 <- colSums(R^2) / pmax(n - 2, 1)
  r1 <- colSums(R[-1, , drop = FALSE] * R[-nrow(R), , drop = FALSE]) / pmax(colSums(R^2), 1e-12)
  r1 <- pmin(pmax(r1, -0.9), 0.9)
  neff <- pmin(pmax(n * (1 - r1) / (1 + r1), 3), n)
  se <- sqrt(s2 / sxx * n / neff)
  bad <- n < 8 | sxx <= 0
  slope[bad] <- NA; se[bad] <- NA
  list(slope = slope, se = se, n = n)
}

# melt-out trend with right-censoring at the ceiling (Tobit) where some years are censored. Warnings of
# the fit are not failures: a fit fails only on an error, no convergence or a non-finite estimate.
censored_trend <- function(M, t, ceiling = 367, max_cens = 0.5) {
  M <- pmin(M, ceiling)
  ols <- ols_trend(M, t)
  slope <- ols$slope; se <- ols$se
  method <- ifelse(is.na(slope), NA_character_, "ols")
  cen <- colSums(M >= ceiling, na.rm = TRUE); n <- colSums(!is.na(M))
  for (j in which(cen > 0)) {
    if (cen[j] / n[j] > max_cens) { slope[j] <- NA; se[j] <- NA; method[j] <- "mostly survived"; next }
    y <- M[, j]; ok <- !is.na(y)
    f <- tryCatch(suppressWarnings(survival::survreg(survival::Surv(y[ok], y[ok] < ceiling) ~ t[ok], dist = "gaussian",
                                                     control = survival::survreg.control(maxiter = 50))),
                  error = function(e) NULL)
    b <- if (is.null(f)) NA_real_ else stats::coef(f)[[2]]
    v <- if (is.null(f)) NA_real_ else tryCatch(stats::vcov(f)[2, 2], error = function(e) NA_real_)
    if (is.null(f) || f$iter[1] >= 50 || !is.finite(b) || !is.finite(v) || v <= 0) {
      slope[j] <- NA; se[j] <- NA; method[j] <- "failed"; next
    }
    slope[j] <- b; se[j] <- sqrt(v); method[j] <- "censored"
  }
  list(slope = slope, se = se, method = method, censored_share = cen / pmax(n, 1))
}
