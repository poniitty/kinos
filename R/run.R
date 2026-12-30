#' Run all kinos steps of a landscape
#'
#' Runs the steps in order and skips those already done (unless `redo`): [check_geolocation()]
#' (Landsat: takes over snowman's result; without it kinos' own check, while the raw images exist), [sample_pixels()], [prepare_observations()], [get_weather()],
#' [prepare_weather()], [fit_snow_model()], [reconstruct_snow()], [snow_trends()], [sensor_effects()] (what
#' sensor differences could add to the trends; Landsat), [map_snow()] and the
#' analyses ([model_daily()], [landscape_snow()], [climate_controls()], [thermal_exposure()],
#' [wind_climate()], [snow_drivers()], [snow_continuity()]) with their summary ([kinos_summary()]). An
#' analysis that cannot be made from the landscape's data (few years, hardly any snow) is left out with a
#' message, and one that fails does not hold up the others: it is named in a warning and repeated by the
#' next `run_kinos()`.
#' Nothing is deleted; use [clean_kinos()] when all work on the data is done.
#'
#' @param ls A landscape from [kinos_landscape()].
#' @param redo Steps to run again even if done (names as in `ls$steps`), or `TRUE` for all.
#' @param maps Make the annual maps.
#' @param analyses Run the analyses and write the summary.
#' @param summary_map Also write the one-file map summary ([map_summary()], default periods), after the
#'   analyses so that it includes the continuity layers.
#' @return The landscape, invisibly.
#' @export
run_kinos <- function(ls, redo = character(0), maps = TRUE, analyses = TRUE, summary_map = FALSE) {
  check_landscape(ls)
  msg("%s: kinos %s", ls$site_name, kinos_build())
  # observations read by a kinos version in which scenes failed with an error (such as the lost
  # shoreline-splash helper on parallel workers in earlier versions): read them again, and everything after them
  if (!isTRUE(redo) && !is.null(ls$steps$observations) && file.exists(lpath(ls, "scenes.rds"))) {
    sc <- readRDS(lpath(ls, "scenes.rds"))
    n_err <- if (is.null(sc$reason)) 0L else sum(grepl("^error", sc$reason))
    geo <- lpath(ls, "geolocation.csv")
    newer_geo <- file.exists(geo) && file.mtime(geo) > file.mtime(lpath(ls, "scenes.rds"))
    moved <- places_changed(ls)
    if (n_err > 0 || newer_geo || moved) {
      msg("%s: %s: prepare_observations() and the later steps again", ls$site_name,
          if (n_err > 0) sprintf("%d scene(s) failed with an error when the observations were read", n_err) else
            if (moved) "snowman has corrected the place of scenes since the observations were read" else
              "the geolocation check is newer than the observations")
      redo <- union(redo, c("observations", "model", "reconstruction", "trends", "maps", "model_daily", "summary"))
    }
  }
  todo <- function(step) isTRUE(redo) || step %in% redo || is.null(ls$steps[[step]])
  if (ls$sensor == "landsat" && todo("geolocation")) {
    imgs <- file.exists(file.path(ls$site_dir, "imagery", basename(list.files(file.path(ls$site_dir, "classifications"), "\\.tif$"))))
    if (!is.null(snowman_geolocation(ls)) || (length(imgs) && all(imgs))) {
      ls <- check_geolocation(ls, redo = TRUE)
      # the observations depend on the check: read them again, and everything after them
      if (!isTRUE(redo)) redo <- union(redo, c("observations", "model", "reconstruction", "trends", "maps", "model_daily", "summary"))
    } else warning("Raw images missing: geolocation check skipped", call. = FALSE)
  }
  if (todo("pixels")) ls <- sample_pixels(ls)
  if (todo("observations")) ls <- prepare_observations(ls)
  # landscapes whose weather came before the wind: get_weather() downloads only the wind (from the cache if there)
  if (todo("weather") || (!isFALSE(ls$settings$weather$wind) && ls$steps$weather$source %in% c("era5land", "era5") &&
                          !has_wind(ls))) ls <- get_weather(ls)
  if (todo("features")) ls <- prepare_weather(ls)
  if (todo("model")) {
    if (ls$sensor == "landsat" && isTRUE(ls$settings$model$sensor_correction)) {
      # the sensors are compared with the help of a first model without the correction
      ls0 <- ls; ls0$settings$model$sensor_correction <- FALSE
      sensor_effects(fit_snow_model(ls0))
    }
    ls <- fit_snow_model(ls)
  }
  if (todo("reconstruction")) ls <- reconstruct_snow(ls) else if (!is.null(ls$steps$reconstruction) &&
      !file.exists(lpath(ls, "reliability.rds")) && length(daily_years(ls, "recon"))) {
    # reconstructed before the reliability rules: assess, and redo what they change
    assess_reliability(ls)
    if (!isTRUE(redo)) redo <- union(redo, c("trends", "maps", "summary"))
  }
  if (todo("trends")) {
    ls <- snow_trends(ls)
    # what differences between the sensors could add to these trends (a diagnostic: never stops the run)
    if (ls$sensor == "landsat") ls <- tryCatch(sensor_effects(ls), error = function(e) {
      warning("sensor_effects(): ", conditionMessage(e), call. = FALSE); ls })
  }
  if (maps && todo("maps")) ls <- map_snow(ls)
  if (analyses && todo("summary")) {
    if (!length(daily_years(ls, "recon"))) {      # landscapes reconstructed before the daily data were stored
      msg("%s: no stored daily reconstruction: reconstruct_snow() again", ls$site_name)
      ls <- reconstruct_snow(ls)
      ls <- snow_trends(ls)
    }
    if (todo("model_daily")) ls <- model_daily(ls)
    landscape_snow(ls)
    # each of the following stands by itself: one that fails does not hold up the others or the summary
    failed <- character(0)
    each <- function(name, expr) tryCatch(expr, error = function(e) {
      failed <<- c(failed, name)
      warning(ls$site_name, ": ", name, " failed: ", conditionMessage(e), call. = FALSE)
    })
    each("climate_controls()", climate_controls(ls))
    each("climate_controls(series = \"images\")", climate_controls(ls, "images"))
    each("thermal_exposure()", thermal_exposure(ls, "recon"))
    each("thermal_exposure(series = \"model\")", thermal_exposure(ls, "model"))
    each("snow_continuity()", snow_continuity(ls, "recon", map = maps))   # before snow_drivers(): its typical continuity
    if (isFALSE(ls$settings$weather$wind) || !has_wind(ls)) {
      if (!isFALSE(ls$settings$weather$wind)) msg("%s: no wind in the weather (get_weather(ls) downloads it): wind shelter without wind directions", ls$site_name)
    } else each("wind_climate()", wind_climate(ls))
    if (requireNamespace("mgcv", quietly = TRUE)) {
      for (r in c("typical", "trend", "variability")) each(sprintf("snow_drivers(response = \"%s\")", r), snow_drivers(ls, r, plot = maps))
    } else msg("snow_drivers() left out: the mgcv package is not installed")
    if (maps && summary_map) map_summary(ls)
    kinos_summary(ls)
    ls <- load_landscape(ls$dir)
    if (length(failed)) {                         # not marked as done, so that the next run_kinos() repeats them
      msg("%s: all else is finished, but %s failed (see the warnings); run_kinos() repeats the analyses", ls$site_name,
          paste(failed, collapse = ", "))
      ls$steps$summary <- NULL
      save_landscape(ls)
    }
  }
  if (!analyses && maps && summary_map) map_summary(ls)
  invisible(ls)
}

# the landscape's weather has the 10 m wind
has_wind <- function(ls) {
  f <- lpath(ls, "weather", "daily.csv.gz")
  if (!file.exists(f)) return(FALSE)
  h <- names(utils::read.csv(gzfile(f), nrows = 2))
  all(c("U", "V") %in% h) && {
    d <- read_csv_any(f); mean(is.finite(d$U)) > 0.95
  }
}
