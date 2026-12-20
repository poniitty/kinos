#' Remove data of a landscape that are no longer needed
#'
#' Nothing in kinos deletes data by itself: when everything that needs the data is done (kinos, but
#' also ruska or other work on the same snowman folder), `clean_kinos()` removes the parts you name.
#'
#' What can be removed:
#' * `"intermediate"`: kinos working files that every step can rebuild (`features.rds`, `curves/`).
#' * `"models"`: the fitted daily models (`model/`). Needed for projections with other weather.
#' * `"observations"`: the observation tables (`obs.rds`, `scenes.rds`).
#' * `"imagery"`: snowman's raw images (`imagery/*.tif`) whose classification exists. Needed by
#'   [check_geolocation()], by `snowman::calc_predictors()`, by a reclassification and by ruska.
#' * `"predictors"`: snowman's predictor rasters (`predictors/`). Needed for a reclassification.
#' * `"daily"`: the stored daily snow probabilities (`daily/`, a few tens of MB). Needed by
#'   [landscape_snow()] and [thermal_exposure()]; [reconstruct_snow()] and [model_daily()] rebuild them.
#'
#' The scene table, the classifications, `snow_variables.tif`, the geolocation check, the weather and
#' all results (annual tables, trends, maps) are never removed.
#'
#' @param ls A landscape from [kinos_landscape()].
#' @param what One or more of `"intermediate"`, `"models"`, `"observations"`, `"imagery"`,
#'   `"predictors"`, `"daily"`.
#' @param dry_run If `TRUE` (default), only lists what would be removed and how much space it takes.
#' @param force Remove the imagery even if [check_geolocation()] has not been run.
#' @return A table of the files (or folders) and their sizes (MB), invisibly; with `dry_run = FALSE`
#'   they are removed.
#' @examples
#' \dontrun{
#' clean_kinos(ls, c("intermediate", "imagery"))                  # what would go, and how much
#' clean_kinos(ls, c("intermediate", "imagery"), dry_run = FALSE) # remove it
#' }
#' @export
clean_kinos <- function(ls, what = "intermediate", dry_run = TRUE, force = FALSE) {
  check_landscape(ls)
  opts <- c("intermediate", "models", "observations", "imagery", "predictors", "daily")
  bad <- setdiff(what, opts)
  if (length(bad)) stop("Unknown part(s): ", paste(bad, collapse = ", "), ". Choose from ", paste(opts, collapse = ", "))
  paths <- character(0)
  if ("intermediate" %in% what) paths <- c(paths, lpath(ls, c("features.rds", "curves")))
  if ("models" %in% what) paths <- c(paths, lpath(ls, "model"))
  if ("daily" %in% what) paths <- c(paths, lpath(ls, "daily"))
  if ("observations" %in% what) paths <- c(paths, lpath(ls, c("obs.rds", "scenes.rds")))
  if ("imagery" %in% what) {
    if (ls$sensor == "landsat" && is.null(ls$steps$geolocation) && !file.exists(lpath(ls, "geolocation.csv")) && !force)
      stop("The geolocation check needs the images: run check_geolocation() first (or force = TRUE)", call. = FALSE)
    img <- list.files(file.path(ls$site_dir, "imagery"), pattern = "\\.tif$", full.names = TRUE)
    img <- img[file.exists(file.path(ls$site_dir, "classifications", basename(img)))]
    paths <- c(paths, img)
  }
  if ("predictors" %in% what) paths <- c(paths, file.path(ls$site_dir, "predictors"))
  paths <- paths[file.exists(paths)]
  size <- vapply(paths, function(p) {
    f <- if (dir.exists(p)) list.files(p, recursive = TRUE, full.names = TRUE, all.files = TRUE) else p
    sum(file.size(f), na.rm = TRUE) / 1e6
  }, numeric(1))
  out <- data.frame(path = paths, mb = round(size, 1), row.names = NULL)
  if (!nrow(out)) { msg("%s: nothing to remove", ls$site_name); return(invisible(out)) }
  if (dry_run) {
    msg("%s: %d file(s)/folder(s), %.0f MB would be removed (dry_run = FALSE removes them)",
        ls$site_name, nrow(out), sum(out$mb))
    return(invisible(out))
  }
  unlink(paths, recursive = TRUE)
  msg("%s: removed %d file(s)/folder(s), %.0f MB", ls$site_name, nrow(out), sum(out$mb))
  invisible(out)
}
