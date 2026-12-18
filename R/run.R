#' Run all kinos steps of a landscape
#'
#' Runs the steps in order and skips those already done (unless `redo`): [check_geolocation()]
#' (Landsat, while the raw images exist), [sample_pixels()], [prepare_observations()], [get_weather()],
#' [prepare_weather()], [fit_snow_model()], [reconstruct_snow()], [snow_trends()] and [map_snow()].
#' Nothing is deleted; use [clean_kinos()] when all work on the data is done.
#'
#' @param ls A landscape from [kinos_landscape()].
#' @param redo Steps to run again even if done (names as in `ls$steps`), or `TRUE` for all.
#' @param maps Make the annual maps.
#' @return The landscape, invisibly.
#' @export
run_kinos <- function(ls, redo = character(0), maps = TRUE) {
  check_landscape(ls)
  todo <- function(step) isTRUE(redo) || step %in% redo || is.null(ls$steps[[step]])
  if (ls$sensor == "landsat" && todo("geolocation")) {
    imgs <- file.exists(file.path(ls$site_dir, "imagery", basename(list.files(file.path(ls$site_dir, "classifications"), "\\.tif$"))))
    if (length(imgs) && all(imgs)) ls <- check_geolocation(ls) else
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
  invisible(ls)
}
