# Wind of the snow season: prevailing drift direction, its strength and their change
#   wind_climate()   yearly drift-season wind, wind rose, change between the hindcast-only and the
#                    image years and trends (results/wind/)
#   read_wind_rose() the drift rose of a period (weights of the wind-shelter predictor)

#' Wind of the snow season and its change
#'
#' Snow is redistributed by wind, and the daily snow model learns the resulting snow pattern (which
#' slopes collect drifts) from the images of the Landsat years. If the snow-season wind has changed
#' since the 1950s (direction or strength), the pattern of the hindcast years may differ from the one
#' learned, and the hindcasts (the `model` series before the images, and the early part of the
#' `combined` series) deserve more caution. This function describes the snow-season wind of every
#' hydrological year from the ERA5-Land 10 m wind (downloaded by [get_weather()] with
#' `weather = list(wind = TRUE)`, the default) and tests whether it changed.
#'
#' **Drift season and drift potential.** Days count when the landscape is frozen: the daily mean
#' temperature at the median elevation of the sampled pixels is below `max_temp` (0 degC), so that snow
#' is on the ground and dry enough to drift. Snow transport grows roughly with the cube of the wind speed
#' above a threshold, so each day's drift potential is the mean over its hours of
#' max(0, speed - 5 m/s)^3, a vector along the hourly wind (`DU`, `DV` of the weather). For weather from
#' daily rasters (no hourly wind) the daily mean wind cubed is used instead.
#'
#' **Per hydrological year** (`wind_annual.csv`): drift days, mean wind speed (m/s) on them, drift
#' potential (`dp`, sum of the daily magnitudes, in thousands of m3/s3), resultant drift (`rdp`, magnitude
#' of the vector sum) and its direction (`drift_from`, degrees from north, the direction the drifting
#' wind comes from), steadiness `rdp / dp` (1 = all drift from one direction), and the direction of the
#' mean wind on drift days (`wind_from`).
#'
#' **Change** (`wind_change.csv`): the hindcast-only years (before the first year with images) against
#' the image years (where the model learned the snow pattern): the difference of the resultant drift
#' direction (degrees, positive = clockwise), of the mean speed and of the drift potential (ratio), with
#' 95 % intervals from resampling years (`n_boot`). Trends over all years (per decade, least squares with
#' AR(1)-adjusted standard errors and Theil-Sen) of the mean speed, the drift potential and the two
#' components of the yearly resultant drift. `changed` is TRUE when the drift direction moved by more
#' than `max_turn` degrees with an interval that excludes 0, or the drift potential changed by more than
#' `max_ratio` (factor) with an interval that excludes 1, or the mean speed trend is significant (|z| >
#' 2) and larger than 3 % per decade.
#'
#' **Calm landscapes.** Where the wind of the weather data (almost) never exceeds the threshold of drifting snow (e.g. ERA5-Land
#' on high tropical mountains), there is no drift direction: with fewer than 10 days of drift in a period its direction and its
#' rose, and the change of the direction and of the drift potential, are NA, and the wind shelter of [snow_drivers()] is not weighted by direction.
#'
#' **Wind rose** (`wind_rose.csv`): the share of the drift potential from each of 16 sectors, for the
#' image years, the hindcast-only years and all years. The image-year rose weights the wind-shelter
#' predictor of [snow_drivers()] (the snow patterns analysed there are those of the image years).
#'
#' @param ls A landscape after [get_weather()] with wind (and, for the image years, [prepare_observations()]).
#' @param max_temp Drift days: daily mean temperature (degC) at the pixels' median elevation below this.
#' @param image_years `c(first, last)` hydrological years with images. Default: from the observations.
#' @param n_boot Resamples of years for the intervals.
#' @param max_turn,max_ratio Thresholds of `changed` (degrees; factor of the drift potential).
#' @param seed Random seed.
#' @return A list (`annual`, `rose`, `change`, `trends`), invisibly; CSV files in `results/wind/`.
#' @export
wind_climate <- function(ls, max_temp = 0, image_years = NULL, n_boot = 1000, max_turn = 20, max_ratio = 1.25,
                         seed = 1) {
  check_landscape(ls)
  w <- read_weather(ls)
  d <- landscape_series(w)
  if (is.null(d$U) || is.null(d$V)) stop("No wind in the weather of ", ls$site_name,
                                          ": run get_weather(ls) again (it downloads only the wind)", call. = FALSE)
  hs <- season_of(ls)$start
  px <- read_pixels(ls)
  z_ref <- sum(w$cells$elev * w$cells$weight) / sum(w$cells$weight)
  lapse <- ls$settings$weather$lapse_rate %||% -0.0065
  Tz <- d$T + lapse * (stats::median(px$elev) - z_ref)
  hourly <- !is.null(d$DU) && mean(is.finite(d$DU)) > 0.95
  if (hourly) { du <- d$DU; dv <- d$DV } else {
    s <- sqrt(d$U^2 + d$V^2); q <- d$WS^3 / pmax(s, 1e-6)   # daily rasters: mean wind cubed along the mean wind
    if (is.null(d$WS)) q <- s^2
    du <- d$U * q; dv <- d$V * q
  }
  d$hyear <- hydro_year(d$date, hs)
  # complete hydrological years only
  full <- tapply(d$date, d$hyear, function(x) length(x) >= 360)
  d$drift <- Tz < max_temp
  keep <- d$hyear %in% as.integer(names(full)[full])
  d <- d[keep, ]; du <- du[keep]; dv <- dv[keep]
  mag <- sqrt(du^2 + dv^2) / 1000
  ws <- if (is.null(d$WS)) sqrt(d$U^2 + d$V^2) else d$WS
  yrs <- sort(unique(d$hyear))
  ann <- do.call(rbind, lapply(yrs, function(y) {
    i <- which(d$hyear == y & d$drift)
    sx <- sum(du[i]) / 1000; sy <- sum(dv[i]) / 1000
    data.frame(hyear = y, drift_days = length(i), mean_speed = if (length(i)) mean(ws[i]) else NA_real_,
               dp = sum(mag[i]), rdp = sqrt(sx^2 + sy^2), drift_u = sx, drift_v = sy,
               drift_from = from_dir(sx, sy), steadiness = if (sum(mag[i]) > 0) sqrt(sx^2 + sy^2) / sum(mag[i]) else NA_real_,
               wind_from = from_dir(sum(d$U[i]), sum(d$V[i])))
  }))
  # image years
  iy <- image_years %||% image_year_range(ls)
  img <- ann$hyear >= iy[1] & ann$hyear <= iy[2]
  # days on which the wind was strong enough to move snow: with fewer than 10 in a period there is no drift direction
  blow <- d$drift & is.finite(mag) & mag > 0
  drifts <- function(sel) sum(blow & sel) >= 10
  pre <- ann$hyear < iy[1]
  # wind rose: share of the drift potential by sector (16 x 22.5 degrees), by the direction the wind comes from
  sec <- (round(from_dir(du, dv) / 22.5) %% 16)
  rose_of <- function(sel) {
    if (!drifts(sel)) return(rep(NA_real_, 16))
    i <- which(blow & sel)
    s <- tapply(mag[i], factor(sec[i], levels = 0:15), sum); s[is.na(s)] <- 0
    if (sum(s) > 0) as.numeric(s / sum(s)) else rep(NA_real_, 16)
  }
  in_img <- d$hyear >= iy[1] & d$hyear <= iy[2]
  rose <- data.frame(sector = 0:15, from_deg = (0:15) * 22.5, image_years = rose_of(in_img),
                     before_images = rose_of(d$hyear < iy[1]), all_years = rose_of(rep(TRUE, nrow(d))))
  # change between the hindcast-only and the image years (resampling years within each period)
  set.seed(seed)
  per_stats <- function(a) c(dir = from_dir(sum(a$drift_u), sum(a$drift_v)), speed = mean(a$mean_speed, na.rm = TRUE),
                             dp = mean(a$dp))
  chg <- NULL
  if (sum(pre) >= 5 && sum(img) >= 5) {
    A <- ann[pre, ]; B <- ann[img, ]
    est <- per_stats(B) - per_stats(A)
    est["dir"] <- ang_diff(per_stats(B)["dir"], per_stats(A)["dir"])
    est["dp"] <- per_stats(B)["dp"] / per_stats(A)["dp"]
    bt <- t(replicate(n_boot, {
      a <- per_stats(A[sample(nrow(A), replace = TRUE), ]); b <- per_stats(B[sample(nrow(B), replace = TRUE), ])
      c(dir = ang_diff(b["dir"], a["dir"]), speed = unname(b["speed"] - a["speed"]), dp = unname(b["dp"] / a["dp"]))
    }))
    sa <- per_stats(A); sb <- per_stats(B)
    none <- c(!drifts(d$hyear < iy[1]), !drifts(in_img))
    if (none[1]) sa["dir"] <- NA; if (none[2]) sb["dir"] <- NA
    if (any(none)) { est[c("dir", "dp")] <- NA; bt[, c("dir", "dp")] <- NA }
    ci <- apply(bt, 2, stats::quantile, c(0.025, 0.975), na.rm = TRUE)
    chg <- data.frame(quantity = c("drift_direction_turn_deg", "mean_speed_diff_ms", "drift_potential_ratio"),
                      before_images = unname(sa),
                      image_years = unname(sb),
                      change = unname(est), lo = ci[1, ], hi = ci[2, ],
                      years_before = sprintf("%d-%d", min(A$hyear), max(A$hyear)),
                      years_images = sprintf("%d-%d", min(B$hyear), max(B$hyear)), row.names = NULL)
  }
  # trends over all years (per decade)
  tr <- do.call(rbind, lapply(c("mean_speed", "dp", "drift_u", "drift_v", "drift_days"), function(v) {
    r <- trend_dec(ann[[v]], ann$hyear)
    data.frame(quantity = v, mean = mean(ann[[v]], na.rm = TRUE), trend = r[["trend"]], se = r[["se"]],
               z = r[["trend"]] / r[["se"]], sen = r[["sen"]], sen_lo = r[["sen_lo"]], sen_hi = r[["sen_hi"]],
               relative_trend = r[["trend"]] / abs(mean(ann[[v]], na.rm = TRUE)), years = sprintf("%d-%d", min(yrs), max(yrs)))
  }))
  sp <- tr[tr$quantity == "mean_speed", ]
  why <- character(0)
  if (!is.null(chg)) {
    a <- chg[1, ]; if (isTRUE(abs(a$change) > max_turn && (a$lo > 0 || a$hi < 0))) why <- c(why, sprintf("drift direction turned %+.0f deg", a$change))
    b <- chg[3, ]; if (isTRUE((b$change > max_ratio || b$change < 1 / max_ratio) && (b$lo > 1 || b$hi < 1)))
      why <- c(why, sprintf("drift potential x %.2f", b$change))
  }
  if (isTRUE(abs(sp$z) > 2 && abs(sp$relative_trend) > 0.03)) why <- c(why, sprintf("mean speed %+.1f %% per decade", 100 * sp$relative_trend))
  summ <- data.frame(changed = length(why) > 0, reason = paste(why, collapse = "; "),
                     prevailing_drift_from = if (drifts(in_img)) from_dir(sum(ann$drift_u[img]), sum(ann$drift_v[img])) else NA_real_,
                     steadiness = mean(ann$steadiness[img], na.rm = TRUE), hourly_wind = hourly,
                     image_years = sprintf("%d-%d", iy[1], iy[2]), max_temp = max_temp)
  dd <- rpath(ls, "wind", "x"); dd <- dirname(dd)
  utils::write.csv(ann, file.path(dd, "wind_annual.csv"), row.names = FALSE)
  utils::write.csv(rose, file.path(dd, "wind_rose.csv"), row.names = FALSE)
  utils::write.csv(tr, file.path(dd, "wind_trends.csv"), row.names = FALSE)
  if (!is.null(chg)) utils::write.csv(chg, file.path(dd, "wind_change.csv"), row.names = FALSE)
  utils::write.csv(summ, file.path(dd, "wind_summary.csv"), row.names = FALSE)
  if (!drifts(in_img)) msg("%s: snow-season wind %d-%d: hardly ever strong enough to move snow (%d days in the image years); no drift direction; %s",
                           ls$site_name, min(yrs), max(yrs), sum(blow & in_img),
                           if (summ$changed) paste("CHANGED:", summ$reason) else "no clear change")
  else msg("%s: snow-season wind %d-%d: drift from %.0f deg (steadiness %.2f, image years)%s; %s", ls$site_name,
      min(yrs), max(yrs), summ$prevailing_drift_from, summ$steadiness,
      if (is.null(chg) || is.na(chg$change[1])) "" else sprintf(", turn since the years before the images %+.0f deg (%.0f..%.0f), drift potential x %.2f",
                                        chg$change[1], chg$lo[1], chg$hi[1], chg$change[3]),
      if (summ$changed) paste("CHANGED:", summ$reason, "- treat the hindcast years with care") else "no clear change")
  invisible(list(annual = ann, rose = rose, change = chg, trends = tr, summary = summ))
}

#' Drift rose of a landscape
#'
#' @param ls A landscape after [wind_climate()].
#' @param period `"image_years"`, `"before_images"` or `"all_years"`.
#' @return Data frame of 16 sectors (`from_deg`, direction the wind comes from) and their share of the
#'   drift potential (`share`), or NULL when [wind_climate()] has not run.
#' @export
read_wind_rose <- function(ls, period = c("image_years", "before_images", "all_years")) {
  period <- match.arg(period)
  f <- rfile(ls, "wind", "wind_rose.csv")
  if (!file.exists(f)) return(NULL)
  r <- utils::read.csv(f)
  data.frame(from_deg = r$from_deg, share = r[[period]])
}

# direction (degrees from north, clockwise) the wind comes from, for a vector (u, v) towards east / north; NA without wind
from_dir <- function(u, v) ifelse(u == 0 & v == 0, NA_real_, (atan2(-u, -v) * 180 / pi) %% 360)
# b - a in degrees, in (-180, 180]
ang_diff <- function(b, a) unname(((b - a + 180) %% 360) - 180)

# hydrological years with images: from the reconstruction, else the kept scenes, else 1984 to now
image_year_range <- function(ls) {
  f <- rfile(ls, "annual_recon.csv.gz", old = "annual_recon.csv.gz")
  if (file.exists(f)) { a <- read_csv_any(f); return(range(a$hyear)) }
  if (file.exists(lpath(ls, "scenes.rds"))) {
    sc <- readRDS(lpath(ls, "scenes.rds")); sc <- sc[sc$keep, ]
    if (nrow(sc)) return(range(hydro_year(sc$date, season_of(ls)$start)))
  }
  c(1984L, as.integer(format(Sys.Date(), "%Y")))
}
