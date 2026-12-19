# Small internal helpers

`%||%` <- function(a, b) if (is.null(a)) b else a

# Progress message with a time stamp
msg <- function(...) {
  if (isTRUE(getOption("kinos.verbose", TRUE))) message(format(Sys.time(), "%H:%M:%S"), "  ", sprintf(...))
}

#' Folder of the kinos cache
#'
#' Downloaded weather and the reanalysis grids are cached here and shared by all landscapes, so a
#' weather cell is downloaded only once. The default is the user cache folder of R
#' (`tools::R_user_dir("kinos", "cache")`); set `options(kinos.cache = "/path")` to use another one,
#' e.g. a project folder on a computing cluster.
#'
#' @return The path of the cache folder (created if needed).
#' @export
kinos_cache <- function() {
  d <- getOption("kinos.cache", tools::R_user_dir("kinos", "cache"))
  dir.create(d, recursive = TRUE, showWarnings = FALSE)
  normalizePath(d, mustWork = FALSE)
}

# Write a file atomically: to a temporary name first, then rename
write_atomic <- function(x, file, writer) {
  dir.create(dirname(file), recursive = TRUE, showWarnings = FALSE)
  tmp <- paste0(file, ".part")
  writer(x, tmp)
  if (file.exists(file)) unlink(file)
  file.rename(tmp, file)
  invisible(file)
}
write_csv_gz <- function(x, file) {
  write_atomic(x, file, function(x, f) {
    con <- gzfile(f, "w"); on.exit(close(con))
    utils::write.csv(x, con, row.names = FALSE)
  })
}
read_csv_any <- function(file, ...) utils::read.csv(file, stringsAsFactors = FALSE, ...)

# Hydrological year of a date (named by the calendar year it ends in), and the day within it
hydro_year <- function(date, start_month = 9L) {
  date <- as.Date(date)
  y <- as.integer(format(date, "%Y")); m <- as.integer(format(date, "%m"))
  if (start_month == 1L) y else ifelse(m >= start_month, y + 1L, y)
}
hydro_day <- function(date, start_month = 9L) {
  date <- as.Date(date)
  hy <- hydro_year(date, start_month)
  start <- as.Date(sprintf("%d-%02d-01", if (start_month == 1L) hy else hy - 1L, start_month))
  as.integer(date - start) + 1L
}
# First day of a hydrological year
hydro_start <- function(hy, start_month = 9L) {
  as.Date(sprintf("%d-%02d-01", hy - (start_month > 1L), start_month))
}

# Sun elevation and azimuth (degrees; azimuth from north, clockwise) at a UTC time and place (NOAA
# solar position approximation, accurate to about 0.01 degrees)
sun_position <- function(time_utc, lon, lat) {
  rad <- pi / 180
  jd <- as.numeric(time_utc) / 86400 + 2440587.5; T <- (jd - 2451545) / 36525
  L0 <- (280.46646 + T * (36000.76983 + T * 0.0003032)) %% 360
  M <- 357.52911 + T * (35999.05029 - 0.0001537 * T); e <- 0.016708634 - T * (0.000042037 + 0.0000001267 * T)
  C <- sin(M * rad) * (1.914602 - T * (0.004817 + 0.000014 * T)) + sin(2 * M * rad) * (0.019993 - 0.000101 * T) +
    sin(3 * M * rad) * 0.000289
  lam <- L0 + C - 0.00569 - 0.00478 * sin((125.04 - 1934.136 * T) * rad)
  eps <- 23 + (26 + (21.448 - T * (46.815 + T * (0.00059 - T * 0.001813))) / 60) / 60 +
    0.00256 * cos((125.04 - 1934.136 * T) * rad)
  decl <- asin(sin(eps * rad) * sin(lam * rad)); y <- tan(eps * rad / 2)^2
  eqt <- 4 / rad * (y * sin(2 * L0 * rad) - 2 * e * sin(M * rad) + 4 * e * y * sin(M * rad) * cos(2 * L0 * rad) -
                    0.5 * y^2 * sin(4 * L0 * rad) - 1.25 * e^2 * sin(2 * M * rad))
  mins <- (as.numeric(time_utc) %% 86400) / 60
  ha <- ((mins + eqt + 4 * lon) / 4 - 180) * rad
  zen <- acos(pmin(1, pmax(-1, sin(lat * rad) * sin(decl) + cos(lat * rad) * cos(decl) * cos(ha))))
  az <- atan2(sin(ha), cos(ha) * sin(lat * rad) - tan(decl) * cos(lat * rad)) / rad + 180
  data.frame(elev = 90 - zen / rad, az = az %% 360)
}

# Acquisition time (UTC) of Landsat images from their snowman file names
# (<sat>_<corr>_<pathrow>_<date>_<proc date>_<coll>_<tier>_<hhmmss>GMT.tif)
landsat_time <- function(files) {
  p <- strsplit(basename(files), "_")
  as.POSIXct(vapply(p, function(z) paste(z[4], sub("GMT.tif$", "", z[8])), ""), format = "%Y%m%d %H%M%S", tz = "UTC")
}

# The site's DEM: predictors/COPDEM.tif (Copernicus GLO-30), or ALOSDEM.tif of earlier snowman versions;
# NULL if there is none
site_dem <- function(site_dir) {
  for (nm in c("COPDEM.tif", "ALOSDEM.tif")) {
    f <- file.path(site_dir, "predictors", nm)
    if (file.exists(f)) return(f)
  }
  NULL
}
