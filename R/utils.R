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
