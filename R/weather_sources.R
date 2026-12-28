#' Daily weather of a landscape
#'
#' Gets the daily weather of the reanalysis cells of one or more landscapes: 2 m air temperature
#' (`T`, degC, daily mean), precipitation (`P`, mm/day) and downward surface solar radiation (`SW`,
#' W/m2, daily mean). Days run in local solar time (UTC + longitude / 15 h).
#'
#' Sources:
#' * `"era5land"` (default): ERA5-Land hourly time series (0.1 degree, from 1950), downloaded from
#'   the Copernicus Climate Data Store (see [cds_check_key()] for the one-time set-up).
#' * `"era5"`: ERA5 hourly time series (0.25 degree, from 1940), likewise. Use it for hindcasts
#'   before 1950.
#' * `"rasters"`: an existing archive of daily GeoTIFFs (see [era_var_map()]).
#'
#' The weather cells of a landscape are the valid cells (ERA5-Land: land cells; ERA5: land fraction
#' at least `min_land`) that overlap it, weighted by their overlap; if none does, the `n_nearest`
#' valid cells, weighted by inverse distance (settings in `kinos_settings()$weather`).
#'
#' Downloads are cached per cell in [kinos_cache()] and shared by all landscapes; only days missing
#' from the cache are downloaded. With several landscapes, all their missing cells are requested
#' together. An interrupted download continues where it stopped when the function is run again.
#'
#' @param x A landscape from [kinos_landscape()], a list of them, or an area (sf, SpatVector or a
#'   vector file).
#' @param source `"era5land"`, `"era5"` or `"rasters"`. Default: the landscape's setting.
#' @param years First and last calendar year. Default: the landscape's setting, or from the start
#'   of the source to the latest available day.
#' @param dir,vars For `source = "rasters"`: the folder of the daily GeoTIFFs and the variable map
#'   from [era_var_map()].
#' @param max_active Requests queued at the CDS at the same time.
#' @param poll Seconds between checks of queued requests.
#' @return For landscapes: the landscape(s), invisibly, with the weather written to
#'   `weather/cells.csv` and `weather/daily.csv.gz` (read it with [read_weather()]). For an area:
#'   a `kinos_weather` object (list of `cells` and `daily`).
#' @export
get_weather <- function(x, source = NULL, years = NULL, dir = NULL, vars = NULL,
                        max_active = 8, poll = 30) {
  lss <- if (inherits(x, "kinos_landscape")) list(x) else if (is.list(x) && length(x) &&
         all(vapply(x, inherits, logical(1), "kinos_landscape"))) x else NULL
  if (is.null(lss)) {      # an area
    s <- kinos_settings()$weather
    return(weather_for_areas(list(read_aoi(x)), source %||% s$source, years, s, dir, vars, max_active, poll)[[1]])
  }
  src <- source %||% lss[[1]]$settings$weather$source
  s <- lss[[1]]$settings$weather
  res <- weather_for_areas(lapply(lss, `[[`, "aoi"), src, years %||% s$years, s, dir, vars, max_active, poll)
  for (k in seq_along(lss)) {
    ls <- lss[[k]]; w <- res[[k]]
    dir.create(lpath(ls, "weather"), showWarnings = FALSE, recursive = TRUE)
    utils::write.csv(w$cells, lpath(ls, "weather", "cells.csv"), row.names = FALSE)
    write_csv_gz(w$daily, lpath(ls, "weather", "daily.csv.gz"))
    lss[[k]] <- mark_done(ls, "weather", source = src, from = min(w$daily$date), to = max(w$daily$date))
    msg("%s: %d weather cell(s), %s to %s", ls$site_name, nrow(w$cells), min(w$daily$date), max(w$daily$date))
  }
  invisible(if (inherits(x, "kinos_landscape")) lss[[1]] else lss)
}

#' Read the weather of a landscape
#'
#' @param ls A landscape from [kinos_landscape()] after [get_weather()].
#' @return A `kinos_weather` object: a list with `cells` (one row per weather cell: id, lon, lat,
#'   elevation `elev` (m), `land`, `weight`, distance from the landscape centre) and `daily` (one row
#'   per cell and day: `cell_id`, `date`, `T`, `P`, `SW`), and `source`.
#' @export
read_weather <- function(ls) {
  check_landscape(ls)
  f <- lpath(ls, "weather", c("cells.csv", "daily.csv.gz"))
  if (!all(file.exists(f))) stop("No weather for ", ls$site_name, ": run get_weather() first")
  d <- read_csv_any(f[2]); d$date <- as.Date(d$date)
  structure(list(cells = read_csv_any(f[1]), daily = d, source = ls$steps$weather$source),
            class = "kinos_weather")
}

#' @export
print.kinos_weather <- function(x, ...) {
  cat("kinos weather (", x$source, "): ", nrow(x$cells), " cell(s), ", format(min(x$daily$date)), " to ",
      format(max(x$daily$date)), "\n", sep = "")
  print(x$cells, row.names = FALSE)
  invisible(x)
}

# Weather of several areas from one source; returns a list of kinos_weather objects
weather_for_areas <- function(areas, source, years, s, dir, vars, max_active, poll) {
  source <- match.arg(source, c("era5land", "era5", "rasters"))
  if (source == "rasters") {
    if (is.null(dir) || is.null(vars)) stop("source = \"rasters\" needs dir and vars (see ?era_var_map)")
    return(lapply(areas, weather_from_rasters, dir = dir, vars = vars, years = years, s = s))
  }
  src <- weather_sources()[[source]]
  grid <- era_grid(source)
  cells <- lapply(areas, select_cells, grid = grid, source = source,
                  min_land = if (source == "era5land") 0 else s$min_land,
                  n_nearest = s$n_nearest, buffer_km = s$buffer_km)
  from <- if (is.null(years)) src$start else max(src$start, as.Date(sprintf("%d-01-01", years[1])))
  latest <- Sys.Date() - 7                      # the time series run about 5 days behind real time
  to <- if (is.null(years)) latest else min(latest, as.Date(sprintf("%d-12-31", years[2])))
  if (from > to) stop("No ", src$label, " data for the years asked (", source, " starts ", src$start, ")")
  all_cells <- unique(do.call(rbind, cells)[, c("cell_id", "lon", "lat")])
  fetch_cells(all_cells, source, from, to, max_active, poll, dewpoint = !isFALSE(s$dewpoint),
              wind = !isFALSE(s$wind))
  lapply(cells, function(cl) {
    daily <- do.call(rbind, lapply(cl$cell_id, function(id) {
      d <- read_cell_cache(source, id)
      d <- d[d$date >= from & d$date <= to, setdiff(names(d), c("dew", "wnd")), drop = FALSE]
      cbind(cell_id = rep(id, nrow(d)), d)
    }))
    structure(list(cells = cl, daily = daily, source = source), class = "kinos_weather")
  })
}

cache_file <- function(source, id) file.path(kinos_cache(), source, paste0(id, ".csv.gz"))

read_cell_cache <- function(source, id) {
  f <- cache_file(source, id)
  if (!file.exists(f)) return(data.frame(date = as.Date(character(0)), T = numeric(0), P = numeric(0), SW = numeric(0),
                                         Td = numeric(0), VPD = numeric(0), U = numeric(0), V = numeric(0),
                                         WS = numeric(0), DU = numeric(0), DV = numeric(0),
                                         dew = integer(0), wnd = integer(0)))
  d <- read_csv_any(f); d$date <- as.Date(d$date)
  for (v in c("Td", "VPD", wind_cols())) if (is.null(d[[v]])) d[[v]] <- rep(NA_real_, nrow(d))
  if (is.null(d$dew)) d$dew <- rep(0L, nrow(d))      # 1: downloaded with the dewpoint asked for
  if (is.null(d$wnd)) d$wnd <- rep(0L, nrow(d))      # 1: with the 10 m wind
  d
}

# daily wind columns of the cache: mean u and v (m/s, towards east / north), mean hourly speed WS and
# the drift-potential vector DU, DV (mean over the hours of the unit wind vector x max(0, speed - 5)^3,
# m3/s3: snow transport grows about with the cube of the wind speed above a threshold near 5 m/s)
wind_cols <- function() c("U", "V", "WS", "DU", "DV")
wind_threshold <- 5

# runs of consecutive dates as list(c(first, last), ...)
date_runs <- function(d) {
  if (!length(d)) return(list())
  d <- sort(unique(d)); br <- c(0, which(diff(as.numeric(d)) > 1), length(d))
  lapply(seq_len(length(br) - 1), function(i) c(d[br[i] + 1], d[br[i + 1]]))
}

# Download the days from..to that are missing from the cache of each cell; with `wind`, days cached
# without the 10 m wind get it in a separate request of the two wind components only
fetch_cells <- function(cells, source, from, to, max_active = 8, poll = 30, dewpoint = TRUE, wind = TRUE) {
  res1 <- fetch_cells_main(cells, source, from, to, max_active, poll, dewpoint, wind)
  if (wind) fetch_cells_wind(cells, source, from, to, max_active, poll)
  invisible(res1)
}

fetch_cells_main <- function(cells, source, from, to, max_active, poll, dewpoint, wind) {
  src <- weather_sources()[[source]]
  parts <- list()
  for (k in seq_len(nrow(cells))) {
    cc <- read_cell_cache(source, cells$cell_id[k])
    # days already cached (with the dewpoint, if asked: caches from before it are downloaded again)
    have <- if (dewpoint) cc$date[cc$dew %in% 1] else cc$date
    gaps <- if (!length(have)) list(c(from, to)) else {
      g <- list()
      if (min(have) > from) g[[length(g) + 1]] <- c(from, min(have) - 1)
      if (max(have) < to) g[[length(g) + 1]] <- c(max(have) + 1, to)
      g
    }
    for (gp in gaps) {
      # one extra day at each end: complete local days need hours of the neighbouring UTC days
      a <- max(src$start, gp[1] - 1); b <- gp[2] + 1
      parts[[length(parts) + 1]] <- data.frame(
        cell = k, from = gp[1], to = gp[2],
        dest = file.path(kinos_cache(), "downloads", source,
                         sprintf("%s_%s_%s.csv", cells$cell_id[k], format(a, "%Y%m%d"), format(b, "%Y%m%d"))),
        dataset = src$dataset, a = a, b = b)
    }
  }
  if (!length(parts)) return(invisible(NULL))
  tasks <- do.call(rbind, parts)
  tasks$inputs <- lapply(seq_len(nrow(tasks)), function(i) list(
    variable = I(c("2m_temperature", "total_precipitation", "surface_solar_radiation_downwards",
                   if (dewpoint) "2m_dewpoint_temperature",
                   if (wind) c("10m_u_component_of_wind", "10m_v_component_of_wind"))),
    location = list(longitude = cells$lon[tasks$cell[i]], latitude = cells$lat[tasks$cell[i]]),
    date = I(paste0(format(tasks$a[i]), "/", format(tasks$b[i]))),
    data_format = "csv"))
  msg("Downloading %s for %d cell(s) (%d request(s))", src$label, length(unique(tasks$cell)), nrow(tasks))
  res <- cds_run(tasks, file.path(kinos_cache(), "downloads", source, "jobs.rds"), max_active, poll)
  bad <- res$status != "done"
  if (any(bad)) warning(sum(bad), " ", src$label, " request(s) failed: ",
                        paste(unique(res$msg[bad]), collapse = "; "), ". Run again to retry them.", call. = FALSE)
  # add the downloads to the cache
  for (i in which(!bad)) {
    k <- res$cell[i]; id <- cells$cell_id[k]
    new <- hourly_to_daily(read_cds_series(res$dest[i]), cells$lon[k])
    new <- new[new$date >= res$from[i] & new$date <= res$to[i], , drop = FALSE]
    new$dew <- rep(as.integer(dewpoint), nrow(new))
    new$wnd <- rep(as.integer(wind && all(c("U", "V") %in% names(new)) && any(is.finite(new$U))), nrow(new))
    old <- read_cell_cache(source, id)
    old <- old[!old$date %in% new$date, , drop = FALSE]
    for (v in setdiff(names(new), names(old))) old[[v]] <- rep(NA_real_, nrow(old))
    d <- rbind(old[, names(new), drop = FALSE], new)
    write_csv_gz(d[order(d$date), ], cache_file(source, id))
    unlink(res$dest[i])
  }
  invisible(res)
}

fetch_cells_wind <- function(cells, source, from, to, max_active, poll) {
  src <- weather_sources()[[source]]
  parts <- list()
  for (k in seq_len(nrow(cells))) {
    cc <- read_cell_cache(source, cells$cell_id[k])
    need <- cc$date[cc$date >= from & cc$date <= to & !cc$wnd %in% 1]
    for (gp in date_runs(need)) {
      a <- max(src$start, gp[1] - 1); b <- gp[2] + 1
      parts[[length(parts) + 1]] <- data.frame(
        cell = k, from = gp[1], to = gp[2],
        dest = file.path(kinos_cache(), "downloads", source,
                         sprintf("%s_wind_%s_%s.csv", cells$cell_id[k], format(a, "%Y%m%d"), format(b, "%Y%m%d"))),
        dataset = src$dataset, a = a, b = b)
    }
  }
  if (!length(parts)) return(invisible(NULL))
  tasks <- do.call(rbind, parts)
  tasks$inputs <- lapply(seq_len(nrow(tasks)), function(i) list(
    variable = I(c("10m_u_component_of_wind", "10m_v_component_of_wind")),
    location = list(longitude = cells$lon[tasks$cell[i]], latitude = cells$lat[tasks$cell[i]]),
    date = I(paste0(format(tasks$a[i]), "/", format(tasks$b[i]))),
    data_format = "csv"))
  msg("Downloading %s 10 m wind for %d cell(s) (%d request(s))", src$label, length(unique(tasks$cell)), nrow(tasks))
  res <- cds_run(tasks, file.path(kinos_cache(), "downloads", source, "jobs_wind.rds"), max_active, poll)
  bad <- res$status != "done"
  if (any(bad)) warning(sum(bad), " ", src$label, " wind request(s) failed: ",
                        paste(unique(res$msg[bad]), collapse = "; "), ". Run again to retry them.", call. = FALSE)
  for (i in which(!bad)) {
    k <- res$cell[i]; id <- cells$cell_id[k]
    new <- hourly_wind_daily(read_cds_series(res$dest[i]), cells$lon[k])
    new <- new[new$date >= res$from[i] & new$date <= res$to[i], , drop = FALSE]
    if (!nrow(new)) { warning("no 10 m wind in ", basename(res$dest[i]), call. = FALSE); next }
    d <- read_cell_cache(source, id)
    j <- match(new$date, d$date); ok <- !is.na(j)
    for (v in wind_cols()) d[[v]][j[ok]] <- new[[v]][ok]
    d$wnd[j[ok]] <- 1L
    write_csv_gz(d[order(d$date), ], cache_file(source, id))
    unlink(res$dest[i])
  }
  invisible(res)
}

# Read a CDS time-series download (CSV, or a zip of CSV/NetCDF files) as hourly data:
# time (UTC, POSIXct), t2m (K), tp (m per hour), ssrd (J/m2 per hour)
read_cds_series <- function(f) {
  if (identical(rawToChar(readBin(f, "raw", 2)), "PK")) {
    td <- tempfile("kinos_zip_"); dir.create(td); on.exit(unlink(td, recursive = TRUE))
    fs <- utils::unzip(f, exdir = td)
    parts <- lapply(fs[grepl("\\.(csv|nc)$", fs)], read_cds_series)
    out <- Reduce(function(a, b) merge(a, b, by = "time", all = TRUE), parts)
    return(out)
  }
  if (grepl("^CDF|^\x89HDF", rawToChar(readBin(f, "raw", 4)), useBytes = TRUE)) return(read_cds_nc(f))
  d <- utils::read.csv(f, stringsAsFactors = FALSE, comment.char = "#")
  names(d) <- tolower(names(d))
  tcol <- intersect(c("valid_time", "time", "date"), names(d))[1]
  if (is.na(tcol)) stop("No time column in ", basename(f), " (columns: ", paste(names(d), collapse = ", "), ")")
  out <- data.frame(time = as.POSIXct(d[[tcol]], tz = "UTC", tryFormats = c("%Y-%m-%d %H:%M:%S", "%Y-%m-%dT%H:%M:%S", "%Y-%m-%d %H:%M", "%Y-%m-%d")))
  alias <- list(t2m = c("t2m", "2m_temperature"), tp = c("tp", "total_precipitation"),
                ssrd = c("ssrd", "surface_solar_radiation_downwards"), d2m = c("d2m", "2m_dewpoint_temperature"),
                u10 = c("u10", "10m_u_component_of_wind"), v10 = c("v10", "10m_v_component_of_wind"))
  for (v in names(alias)) {
    col <- intersect(alias[[v]], names(d))[1]
    if (!is.na(col)) out[[v]] <- as.numeric(d[[col]])
  }
  out
}

read_cds_nc <- function(f) {
  r <- terra::rast(f)
  tm <- terra::time(r)
  v <- sub("_.*$", "", names(r))
  out <- NULL
  for (nm in unique(v)) {
    x <- data.frame(time = as.POSIXct(tm[v == nm], tz = "UTC"))
    x[[nm]] <- as.numeric(terra::values(r[[which(v == nm)]], mat = TRUE)[1, ])
    out <- if (is.null(out)) x else merge(out, x, by = "time", all = TRUE)
  }
  out
}

# Hourly reanalysis values to daily values in local solar time at longitude `lon`.
# Accumulated variables (tp, ssrd) are the amounts of the hour ending at the time stamp; if they
# come accumulated from 00 UTC (ERA5-Land's convention in its gridded files), they are
# de-accumulated first. Only complete days (24 hours) are kept.
hourly_to_daily <- function(h, lon) {
  h <- h[order(h$time), , drop = FALSE]
  h <- h[!duplicated(h$time), , drop = FALSE]
  # both come from one product with one convention, which the radiation shows without doubt; precipitation
  # alone can leave it open where showers are rare
  acc <- c(ssrd = FALSE, tp = FALSE)
  for (v in intersect(names(acc), names(h))) acc[[v]] <- isTRUE(is_accumulated(h$time, h[[v]]))
  if (acc[["ssrd"]] && "tp" %in% names(h)) acc[["tp"]] <- TRUE
  for (v in names(acc)[acc]) h[[v]] <- deaccumulate(h$time, h[[v]])
  off <- round(lon / 15) * 3600
  # an accumulation stamped at t covers the hour before t; place it in the middle of that hour
  day_inst <- as.Date(h$time + off, tz = "UTC")
  day_acc <- as.Date(h$time + off - 1800, tz = "UTC")
  agg <- function(x, day, fun) {
    ok <- !is.na(x)
    n <- tapply(ok, day, sum)
    v <- tapply(x[ok], day[ok], fun)
    v <- v[match(names(n), names(v))]
    v[n < 24] <- NA
    stats::setNames(as.numeric(v), names(n))
  }
  Tm <- agg(h$t2m - 273.15, day_inst, mean)
  Td <- VPD <- NULL
  if ("d2m" %in% names(h)) {
    Td <- agg(h$d2m - 273.15, day_inst, mean)
    # daily mean of the hourly vapour pressure deficit (kPa): the deficit of the daily means would be
    # too small, saturation vapour pressure being convex in temperature
    VPD <- agg(pmax(sat_vp(h$t2m - 273.15) - sat_vp(h$d2m - 273.15), 0), day_inst, mean)
  }
  P <- if ("tp" %in% names(h)) agg(pmax(h$tp, 0) * 1000, day_acc, sum) else NULL
  SW <- if ("ssrd" %in% names(h)) agg(pmax(h$ssrd, 0), day_acc, sum) / 86400 else NULL
  days <- sort(unique(c(names(Tm), names(P), names(SW))))
  out <- data.frame(date = as.Date(days), T = round(Tm[days], 3),
                    P = if (is.null(P)) NA_real_ else round(P[days], 4),
                    SW = if (is.null(SW)) NA_real_ else round(SW[days], 3),
                    Td = if (is.null(Td)) NA_real_ else round(Td[days], 3),
                    VPD = if (is.null(VPD)) NA_real_ else round(VPD[days], 4), row.names = NULL)
  if (all(c("u10", "v10") %in% names(h))) {
    wd <- hourly_wind_daily(h, lon)
    out <- cbind(out, wd[match(out$date, wd$date), wind_cols()])
  } else for (v in wind_cols()) out[[v]] <- NA_real_
  out[stats::complete.cases(out[, c("date", "T", "P", "SW")]), , drop = FALSE]
}

# Hourly 10 m wind (u10, v10, m/s) to daily wind in local solar time: mean components, mean speed and
# the drift-potential vector (see wind_cols()); complete days only
hourly_wind_daily <- function(h, lon) {
  if (!all(c("u10", "v10") %in% names(h)))
    return(data.frame(date = as.Date(character(0)), U = numeric(0), V = numeric(0), WS = numeric(0),
                      DU = numeric(0), DV = numeric(0)))
  h <- h[order(h$time), , drop = FALSE]
  h <- h[!duplicated(h$time) & is.finite(h$u10) & is.finite(h$v10), , drop = FALSE]
  day <- as.Date(h$time + round(lon / 15) * 3600, tz = "UTC")
  s <- sqrt(h$u10^2 + h$v10^2)
  q <- pmax(s - wind_threshold, 0)^3 / pmax(s, 1e-6)
  n <- tapply(rep(1, nrow(h)), day, sum)
  m <- function(x) as.numeric(tapply(x, day, mean))
  out <- data.frame(date = as.Date(names(n)), U = round(m(h$u10), 3), V = round(m(h$v10), 3), WS = round(m(s), 3),
                    DU = round(m(h$u10 * q), 2), DV = round(m(h$v10 * q), 2), row.names = NULL)
  out[as.numeric(n) >= 24, , drop = FALSE]
}

# Does an hourly series come accumulated from 00 UTC? Such a series never falls within the UTC day and
# sometimes rises; hourly amounts fall as often as they rise (constant amounts, as in made-up data, never
# rise). NA with fewer than 48 hours to judge from.
is_accumulated <- function(time, x) {
  hr <- as.integer(format(time, "%H", tz = "UTC"))
  dx <- c(NA, diff(x))
  inside <- hr >= 2 & !is.na(dx) & x > 0
  if (sum(inside) < 48) return(NA)
  mean(dx[inside] >= -1e-9) >= 0.98 && mean(dx[inside] > 1e-12) >= 0.02
}
# Hourly amounts from a series accumulated from 00 UTC
deaccumulate <- function(time, x) {
  hr <- as.integer(format(time, "%H", tz = "UTC"))
  out <- c(NA, diff(x))
  out[hr == 1] <- x[hr == 1]                                          # first hour of the UTC day
  pmax(out, 0)
}

#' Variable map of a daily GeoTIFF archive
#'
#' Describes an existing archive of daily weather rasters for `get_weather(source = "rasters")`:
#' one GeoTIFF per variable and year, one layer per day, with the dates in the layer times or names.
#' For each variable give the part of the file name that identifies it, and the scale and offset
#' that turn the stored values into kinos units: `T` degC, `P` mm/day, `SW` W/m2 (downward surface
#' solar radiation; daily mean).
#'
#' @param T,P,SW Each a list with `pattern`, `scale` and `offset`, or a pattern alone (scale 1,
#'   offset 0).
#' @param Td Optional dewpoint temperature (degC after scale and offset), likewise.
#' @param U,V Optional daily mean 10 m wind components (m/s, towards east and north), likewise. Daily
#'   means give no drift potential (hourly winds are needed): [wind_climate()] then weights by the cube of
#'   the daily mean speed instead.
#' @param file_regex Template of the file names: `{pattern}` and `{year}` are replaced.
#' @param elev Optional raster of the elevation (m) of the weather grid cells. Default: the ERA5
#'   orography, when the archive is on the ERA5 grid.
#' @return A list for the `vars` argument of [get_weather()].
#' @examples
#' era_var_map(T = list(pattern = "2m_temperature", scale = 0.1, offset = -273.15),
#'             P = list(pattern = "total_precipitation", scale = 0.01, offset = 0),
#'             SW = list(pattern = "surface_solar_radiation_downwards", scale = 1 / 86400, offset = 0))
#' @export
era_var_map <- function(T, P, SW, Td = NULL, U = NULL, V = NULL, file_regex = "^ERA5_daily_{pattern}_{year}.*\\.tif$", elev = NULL) {
  fix <- function(v) {
    if (is.character(v)) v <- list(pattern = v)
    utils::modifyList(list(scale = 1, offset = 0), v)
  }
  vars <- list(T = fix(T), P = fix(P), SW = fix(SW))
  if (!is.null(Td)) vars$Td <- fix(Td)
  if (!is.null(U) && !is.null(V)) { vars$U <- fix(U); vars$V <- fix(V) }
  list(vars = vars, file_regex = file_regex, elev = elev)
}

# Weather of one area from a daily GeoTIFF archive
weather_from_rasters <- function(aoi, dir, vars, years, s) {
  files_of <- function(v, yr = "[0-9]{4}") {
    rx <- gsub("{year}", yr, gsub("{pattern}", vars$vars[[v]]$pattern, vars$file_regex, fixed = TRUE), fixed = TRUE)
    list.files(dir, pattern = rx, full.names = TRUE)
  }
  f0 <- files_of("T")
  if (!length(f0)) stop("No files for T in ", dir, " (", vars$file_regex, ")")
  yrs <- as.integer(sub(".*?([0-9]{4}).*", "\\1", sub(vars$vars$T$pattern, "", basename(f0), fixed = TRUE), perl = TRUE))
  if (!is.null(years)) yrs <- yrs[yrs >= years[1] & yrs <= years[2]]
  tmpl <- terra::rast(f0[1])[[1]]
  rot <- terra::xmax(tmpl) > 180.5
  # grid of the archive: valid where it has data; land and elevation from ERA5 where it is on that grid
  g <- if (rot) terra::rotate(tmpl) else tmpl
  terra::crs(g) <- "EPSG:4326"
  valid <- terra::ifel(is.na(g), NA, 1)
  e5 <- tryCatch(era_grid("era5"), error = function(e) NULL)
  xy <- terra::xyFromCell(g, seq_len(terra::ncell(g)))
  landv <- if (!is.null(e5)) terra::extract(e5[["land"]], xy)[, 1] else rep(1, nrow(xy))
  elevv <- if (!is.null(vars$elev)) terra::extract(terra::rast(vars$elev), xy)[, 1] else
    if (!is.null(e5)) terra::extract(e5[["elev"]], xy)[, 1] else rep(NA_real_, nrow(xy))
  land <- valid * terra::setValues(g, landv)
  grid <- c(land, terra::setValues(g, elevv)); names(grid) <- c("land", "elev")
  cl <- select_cells(aoi, grid, "rasters", s$min_land, s$n_nearest, s$buffer_km)
  daily <- NULL
  for (v in names(vars$vars)) {
    fs <- files_of(v)
    fy <- as.integer(sub(".*?([0-9]{4}).*", "\\1", sub(vars$vars[[v]]$pattern, "", basename(fs), fixed = TRUE), perl = TRUE))
    fs <- fs[fy %in% yrs]
    if (!length(fs)) stop("No files for ", v, " in ", dir)
    x <- do.call(rbind, lapply(fs, function(f) {
      r <- terra::rast(f)
      lo <- if (rot) ifelse(cl$lon < 0, cl$lon + 360, cl$lon) else cl$lon
      vals <- terra::extract(r, cbind(lo, cl$lat))
      dts <- layer_dates(r)
      data.frame(cell_id = rep(cl$cell_id, each = length(dts)), date = rep(dts, nrow(cl)),
                 value = as.numeric(t(as.matrix(vals))))
    }))
    x$value <- x$value * vars$vars[[v]]$scale + vars$vars[[v]]$offset
    names(x)[3] <- v
    daily <- if (is.null(daily)) x else merge(daily, x, by = c("cell_id", "date"))
  }
  daily <- daily[stats::complete.cases(daily), ]
  if (is.null(daily$Td)) daily$Td <- NA_real_
  daily$VPD <- vpd(daily$T, daily$Td)          # from daily means: a lower bound of the daily mean deficit
  if (!is.null(daily$U)) { daily$WS <- sqrt(daily$U^2 + daily$V^2); daily$DU <- NA_real_; daily$DV <- NA_real_ }
  structure(list(cells = cl, daily = daily[order(daily$cell_id, daily$date), ], source = "rasters"),
            class = "kinos_weather")
}

layer_dates <- function(r) {
  tm <- tryCatch(terra::time(r), error = function(e) NULL)
  if (!is.null(tm) && !all(is.na(tm))) return(as.Date(tm))
  d <- as.Date(substr(gsub("[^0-9]", "", names(r)), 1, 8), "%Y%m%d")
  if (anyNA(d)) stop("Dates of the layers of ", terra::sources(r)[1], " not found (layer times or names)")
  d
}

#' Saturation vapour pressure and vapour pressure deficit
#'
#' Saturation vapour pressure over water (Tetens / Magnus form), in kPa:
#' `0.6108 * exp(17.27 * T / (T + 237.3))`. The vapour pressure deficit is `sat_vp(T) - sat_vp(Td)`:
#' the actual vapour pressure is the saturation vapour pressure at the dewpoint. From daily means of `T`
#' and `Td` it is too small (the curve is convex); the weather downloaded by kinos therefore also
#' holds `VPD`, the daily mean of the hourly deficits.
#'
#' @param T Air temperature (degC).
#' @param Td Dewpoint temperature (degC).
#' @return kPa.
#' @export
sat_vp <- function(T) 0.6108 * exp(17.27 * T / (T + 237.3))

#' @rdname sat_vp
#' @export
vpd <- function(T, Td) pmax(sat_vp(T) - sat_vp(pmin(Td, T)), 0)
