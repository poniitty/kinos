#' Weather features of a landscape
#'
#' Turns the daily weather of a landscape (from [get_weather()]) into the features of the daily snow
#' model, on elevation bands of the sampled pixels. The landscape series is the weighted mean of its
#' weather cells; temperature is lapse-rate adjusted from the cells' mean elevation to each band, and
#' precipitation is split into snow and rain at the band temperature. All features use only weather up
#' to each day:
#' * `snow_m<tau>`, `pdd_m<tau>`, `radpdd_m<tau>`, `rain_m<tau>`: exponentially weighted memories of
#'   snowfall, positive degree days, radiation-weighted degree days and rain;
#' * `bucket1`, `bucket2`: simple degree-day snowpacks;
#' * `T_d1`, `T_m3`, `snow_d3`: current weather;
#' * `sun_elev`, `day_len`, `doy_sin`, `doy_cos`: season;
#' * with `weather = list(humidity = TRUE)` (needs the dewpoint, downloaded by default): `Td_d1` (band
#'   dewpoint, lapse rate `dewpoint_lapse`), `dpdd_m<tau>` (memories of positive dewpoint degree days:
#'   vapour condensing on the snow) and `vpd_d1` (vapour pressure deficit). `phase = "wetbulb"` splits
#'   rain and snow at an approximate wet-bulb temperature (air temperature minus a third of the
#'   dewpoint depression) instead of the air temperature.
#'
#' The series starts `spinup_days` before the first hydrological year, so that the first year has
#' spun-up memories; that year is the first year of the hindcast. A pixel-calibrated snowpack is added
#' by [fit_snow_model()] (calibrated within each cross-fitting fold).
#'
#' @param ls A landscape after [sample_pixels()] and [get_weather()].
#' @return The landscape, invisibly; `features.rds` in its folder (an intermediate file, see
#'   [clean_kinos()]).
#' @export
prepare_weather <- function(ls) {
  check_landscape(ls)
  sw <- ls$settings$weather
  info <- ls$detected$info
  if (is.null(info)) stop("Run sample_pixels() first")
  hs <- season_of(ls)$start
  w <- read_weather(ls)
  d <- landscape_series(w)
  z_ref <- sum(w$cells$elev * w$cells$weight) / sum(w$cells$weight)

  # hydrological years with spun-up weather and complete data
  y1 <- hydro_year(min(d$date) + sw$spinup_days, hs)
  if (hydro_start(y1, hs) - sw$spinup_days < min(d$date)) y1 <- y1 + 1L
  y2 <- hydro_year(max(d$date), hs)
  if (hydro_start(y2 + 1L, hs) - 1 > max(d$date)) y2 <- y2 - 1L
  if (y2 < y1) stop("The weather series is too short")
  d <- d[d$date >= hydro_start(y1, hs) - sw$spinup_days & d$date <= hydro_start(y2 + 1L, hs) - 1, ]
  W <- make_weather(d, info$z_bands, z_ref, info$lat, sw)
  W$z_ref <- z_ref; W$daily <- d; W$lat <- info$lat; W$years <- c(y1, y2); W$hydro_start_month <- hs
  saveRDS(W, lpath(ls, "features.rds"), compress = FALSE)
  msg("%s: weather features %s to %s (%d bands, reference elevation %.0f m); hindcast years %d-%d",
      ls$site_name, min(d$date), max(d$date), length(info$z_bands), z_ref, y1, y2)
  invisible(mark_done(ls, "features", years = c(y1, y2)))
}

# weighted mean of the weather cells, one row per day, no gaps
landscape_series <- function(w) {
  dd <- w$daily
  dd$wt <- w$cells$weight[match(dd$cell_id, w$cells$cell_id)]
  agg <- function(v) tapply(dd[[v]] * dd$wt, dd$date, sum) / tapply(dd$wt, dd$date, sum)
  d <- data.frame(date = as.Date(names(agg("T"))), T = as.numeric(agg("T")), P = as.numeric(agg("P")),
                  SW = as.numeric(agg("SW")))
  hum <- intersect(c("Td", "VPD", wind_cols()), names(dd))
  hum <- hum[vapply(hum, function(v) mean(is.finite(dd[[v]])) > 0.95, logical(1))]
  for (v in hum) { dv <- dd[is.finite(dd[[v]]), ]
    a <- tapply(dv[[v]] * dv$wt, dv$date, sum) / tapply(dv$wt, dv$date, sum)
    d[[v]] <- as.numeric(a[as.character(d$date)]) }
  all <- data.frame(date = seq(min(d$date), max(d$date), by = "day"))
  d <- merge(all, d, all.x = TRUE)
  for (v in c("T", "P", "SW", hum)) if (anyNA(d[[v]])) {
    if (v %in% wind_cols() && mean(is.na(d[[v]])) > 0.05) { d[[v]] <- NULL; next }
    msg("  filling %d missing days of %s", sum(is.na(d[[v]])), v)
    d[[v]] <- stats::approx(seq_along(d[[v]]), d[[v]], seq_along(d[[v]]), rule = 2)$y
  }
  d$P <- ifelse(d$P < 0.1, 0, d$P); d$SW <- pmax(d$SW, 0)
  d
}

ema_sum <- function(x, tau) matrix(as.numeric(stats::filter(x, exp(-1 / tau), method = "recursive")), nrow = NROW(x))
roll_sum_past <- function(x, k) {
  f <- matrix(as.numeric(stats::filter(x, rep(1, k), sides = 1)), nrow = NROW(x))
  f[is.na(f)] <- 0
  f
}
degree_day_bucket <- function(snowf, pdd, ddf) {
  swe <- matrix(0, nrow(snowf), ncol(snowf)); s <- numeric(ncol(snowf))
  for (t in seq_len(nrow(snowf))) { s <- pmax(0, s + snowf[t, ] - ddf * pdd[t, ]); swe[t, ] <- s }
  swe
}

# weather-memory features on elevation bands; d: data.frame(date, T, P, SW) at elevation z_ref
make_weather <- function(d, z_bands, z_ref, lat, sw) {
  nd <- nrow(d); nb <- length(z_bands)
  Tb <- matrix(d$T, nd, nb) + matrix(sw$lapse_rate * (z_bands - z_ref), nd, nb, byrow = TRUE)
  P  <- matrix(d$P, nd, nb)
  has_td <- !is.null(d$Td) && all(is.finite(d$Td))
  if ((isTRUE(sw$humidity) || identical(sw$phase, "wetbulb")) && !has_td)
    stop("The settings use humidity, but the weather has no dewpoint: get_weather() again (dewpoint = TRUE)")
  Tdb <- if (has_td) pmin(matrix(d$Td, nd, nb) + matrix((sw$dewpoint_lapse %||% -0.002) * (z_bands - z_ref), nd, nb, byrow = TRUE), Tb) else NULL
  # phase by air temperature, or by an approximate wet-bulb temperature (one third of the way from the
  # air temperature to the dewpoint): in dry air snow falls at higher air temperatures
  Tph <- if (identical(sw$phase, "wetbulb")) Tb - (Tb - Tdb) / 3 else Tb
  snowf <- P * stats::plogis((sw$rain_snow_T - Tph) / sw$rain_snow_width)
  rain  <- P - snowf
  pdd   <- pmax(Tb, 0)
  radpdd <- pdd * matrix(d$SW, nd, nb) / 100
  band <- list()
  mt <- sw$memory_tau
  for (tau in mt$snow)   band[[paste0("snow_m", tau)]]   <- ema_sum(snowf, tau)
  for (tau in mt$pdd)    band[[paste0("pdd_m", tau)]]    <- ema_sum(pdd, tau)
  for (tau in mt$radpdd) band[[paste0("radpdd_m", tau)]] <- ema_sum(radpdd, tau)
  for (tau in mt$rain)   band[[paste0("rain_m", tau)]]   <- ema_sum(rain, tau)
  for (k in seq_along(sw$bucket_ddf)) band[[paste0("bucket", k)]] <- degree_day_bucket(snowf, pdd, sw$bucket_ddf[k])
  band$T_d1    <- Tb
  band$T_m3    <- roll_sum_past(Tb, 3) / 3
  band$snow_d3 <- roll_sum_past(snowf, 3)
  if (isTRUE(sw$humidity)) {
    band$Td_d1 <- Tdb
    dpdd <- pmax(Tdb, 0)                 # positive dewpoint: vapour condenses on the snow and melts it
    for (tau in sw$dew_tau %||% c(5, 20)) band[[paste0("dpdd_m", tau)]] <- ema_sum(dpdd, tau)
    band$vpd_d1 <- vpd(Tb, Tdb)
  }
  doy <- as.integer(format(d$date, "%j"))
  common <- data.frame(sun_elev = noon_elevation(lat, doy), day_len = day_length(lat, doy),
                       doy_sin = sin(2 * pi * doy / 365.25), doy_cos = cos(2 * pi * doy / 365.25))
  list(dates = d$date, bands = z_bands, band = band, common = common,
       raw = list(T = Tb, snowf = snowf, rain = rain, pdd = pdd, Td = Tdb))
}
