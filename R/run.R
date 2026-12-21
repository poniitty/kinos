#' Run all kinos steps of a landscape
#'
#' Runs the steps in order and skips those already done (unless `redo`): [check_geolocation()]
#' (Landsat, while the raw images exist), [sample_pixels()], [prepare_observations()], [get_weather()],
#' [prepare_weather()], [fit_snow_model()], [reconstruct_snow()], [snow_trends()], [map_snow()] and the
#' analyses ([model_daily()], [landscape_snow()], [climate_controls()], [thermal_exposure()],
#' [change_controls()], [snow_continuity()]) with their summary ([kinos_summary()]).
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
  todo <- function(step) isTRUE(redo) || step %in% redo || is.null(ls$steps[[step]])
  if (ls$sensor == "landsat" && todo("geolocation")) {
    imgs <- file.exists(file.path(ls$site_dir, "imagery", basename(list.files(file.path(ls$site_dir, "classifications"), "\\.tif$"))))
    if (length(imgs) && all(imgs)) ls <- check_geolocation(ls, redo = TRUE) else
      warning("Raw images missing: geolocation check skipped", call. = FALSE)
  }
  if (todo("pixels")) ls <- sample_pixels(ls)
  if (todo("observations")) ls <- prepare_observations(ls)
  if (todo("weather")) ls <- get_weather(ls)
  if (todo("features")) ls <- prepare_weather(ls)
  if (todo("model")) ls <- fit_snow_model(ls)
  if (todo("reconstruction")) ls <- reconstruct_snow(ls)
  if (todo("trends")) ls <- snow_trends(ls)
  if (maps && todo("maps")) ls <- map_snow(ls)
  if (analyses && todo("summary")) {
    if (!length(daily_years(ls, "recon"))) {      # landscapes reconstructed before the daily data were stored
      msg("%s: no stored daily reconstruction: reconstruct_snow() again", ls$site_name)
      ls <- reconstruct_snow(ls)
      ls <- snow_trends(ls)
    }
    if (todo("model_daily")) ls <- model_daily(ls)
    landscape_snow(ls)
    climate_controls(ls)
    thermal_exposure(ls, "recon")
    thermal_exposure(ls, "model")
    change_controls(ls)
    snow_continuity(ls, "recon", map = maps)
    if (maps && summary_map) map_summary(ls)
    kinos_summary(ls)
    ls <- load_landscape(ls$dir)
  }
  if (!analyses && maps && summary_map) map_summary(ls)
  invisible(ls)
}
