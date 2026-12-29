#' Remove data of a landscape that are no longer needed
#'
#' Nothing in kinos deletes data by itself: when everything that needs the data is done (kinos, but
#' also ruska or other work on the same snowman folder), `clean_kinos()` removes the parts you name.
#'
#' What can be removed:
#' * `"intermediate"`: working files that the steps rebuild (`features.rds`, `curves/`; tens of MB, the
#'   largest part of a landscape).
#' * `"daily"`: the daily snow probabilities (`daily/`, ~10 MB). Needed to run [landscape_snow()] and
#'   [thermal_exposure()] again; [reconstruct_snow()] and [model_daily()] rebuild them.
#' * `"models"`: the fitted daily models and their weather kit (`model/`, ~10 MB). Needed for
#'   projections with other weather, [model_daily()], the driver analyses, [climate_controls()],
#'   [thermal_exposure()] and [downscale_weather()].
#' * `"observations"`: the observation tables (`obs.rds`, `scenes.rds`).
#' * `"work"`: all of the above and the per-fold model spread (`results/diagnostics/annual_model_folds.csv.gz`):
#'   what stays is the long-term record of the landscape (`results/`, `summary/`, `weather/`,
#'   `pixels.rds`, `geolocation.csv`, `kinos.rds`), typically 15-25 MB, mostly the annual maps.
#' * `"final"`: everything in the landscape folder but the long-term results: `summary/`, `results/`
#'   (without the per-fold model spread), `pixels.rds` and `kinos.rds` stay; the working files, the
#'   weather (`weather/`, re-downloadable from the shared cache), the geolocation table and any results
#'   left in the old places go. Refused until [kinos_summary()] has run and the results are in
#'   `results/`. Afterwards no step can be rerun; the results can still be read (`read_annual()`,
#'   `read_pixels()`, the CSV files and maps). Typically 15-20 MB remain, mostly the annual maps.
#' * `"imagery"`: snowman's raw images (`imagery/*.tif`) whose classification exists. Needed by
#'   [check_geolocation()], by `snowman::calc_predictors()`, by a reclassification and by ruska.
#' * `"predictors"`: snowman's predictor rasters (`predictors/`). Needed for a reclassification.
#'
#' The scene table of snowman, the classifications, `snow_variables.tif`, the geolocation check, the
#' weather (except with `"final"`), `results/` (other than the fold spread) and `summary/` are never
#' removed.
#'
#' @param ls A landscape from [kinos_landscape()].
#' @param what One or more of `"intermediate"`, `"daily"`, `"models"`, `"observations"`, `"work"`,
#'   `"final"`, `"imagery"`, `"predictors"`.
#' @param dry_run If `TRUE` (default), only lists what would be removed and how much space it takes.
#' @param force Remove the imagery even if [check_geolocation()] has not been run.
#' @return A table of the files (or folders) and their sizes (MB), invisibly; with `dry_run = FALSE`
#'   they are removed.
#' @examples
#' \dontrun{
#' clean_kinos(ls, c("intermediate", "imagery"))                  # what would go, and how much
#' clean_kinos(ls, c("intermediate", "imagery"), dry_run = FALSE) # remove it
#' clean_kinos(ls, "work", dry_run = FALSE)                       # keep results, summary and weather
#' clean_kinos(ls, "final", dry_run = FALSE)                      # keep only the long-term results
#' }
#' @export
clean_kinos <- function(ls, what = "intermediate", dry_run = TRUE, force = FALSE) {
  check_landscape(ls)
  opts <- c("intermediate", "models", "observations", "imagery", "predictors", "daily", "work", "final")
  bad <- setdiff(what, opts)
  if (length(bad)) stop("Unknown part(s): ", paste(bad, collapse = ", "), ". Choose from ", paste(opts, collapse = ", "))
  paths <- character(0)
  if ("final" %in% what) {
    need <- c(file.path("summary", "key_numbers.csv"), file.path("results", "annual_recon.csv.gz"))
    miss <- need[!file.exists(lpath(ls, need))]
    if (length(miss)) stop("Not cleaned to the final results: missing ", paste(miss, collapse = ", "),
                           ". Run kinos_summary() (and, for landscapes from before results/, snow_trends() and the analyses) first",
                           call. = FALSE)
    old_maps <- lpath(ls, "maps")
    if (dir.exists(old_maps) && !dir.exists(lpath(ls, "results", "maps")))
      stop("The maps are still in maps/ (older layout): run map_snow() again, or move them to results/maps/, first", call. = FALSE)
    keep <- c("summary", "results", "pixels.rds", "kinos.rds")
    top <- list.files(ls$dir, all.files = TRUE, no.. = TRUE)
    paths <- c(paths, file.path(ls$dir, setdiff(top, keep)), lpath(ls, "results", "diagnostics", "annual_model_folds.csv.gz"))
  }
  if ("work" %in% what) {
    what <- union(what, c("intermediate", "daily", "models", "observations"))
    paths <- c(paths, lpath(ls, "results", "diagnostics", "annual_model_folds.csv.gz"))
  }
  if ("intermediate" %in% what) paths <- c(paths, lpath(ls, c("features.rds", "curves")))
  if ("models" %in% what) paths <- c(paths, lpath(ls, "model"))
  if ("daily" %in% what) paths <- c(paths, lpath(ls, "daily"))
  if ("observations" %in% what) paths <- c(paths, lpath(ls, c("obs.rds", "scenes.rds")))
  if ("imagery" %in% what) {
    if (ls$sensor == "landsat" && is.null(ls$steps$geolocation) && !file.exists(lpath(ls, "geolocation.csv")) &&
        is.null(snowman_geolocation(ls)) && !force)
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
