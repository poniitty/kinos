#' Create or open a kinos landscape
#'
#' A landscape links the snowman outputs of one site to a kinos output folder. The snowman workflow
#' must have been run for the site (download, predictors, classification and snow variables, which
#' `snowman::calc_snow_variables()` writes to `snow_variables.tif` in the site folder). All
#' kinos steps take the landscape as their first argument and write their results into its folder.
#' By default that is the subfolder `kinos/` of the snowman site folder, so everything of one area is
#' in one place (`<snowman_dir>/<site_name>/kinos/`); with `out_dir`, it is `<out_dir>/<site_name>/`.
#' The landscape is saved there as `kinos.rds`; calling `kinos_landscape()` again with the same
#' arguments opens it.
#'
#' @param site_name Name of the site, as in snowman (the folder `<snowman_dir>/<site_name>/`).
#' @param snowman_dir The snowman base directory (`base_landsat_dir` or `base_sentinel2_dir`).
#' @param out_dir Optional base directory of the kinos outputs, if they should not be in the snowman
#'   site folder. Each landscape gets its own folder in it.
#' @param aoi Optional area of the landscape (sf, SpatVector or a vector file). Default: the extent of
#'   the snow variables raster.
#' @param settings Settings from [kinos_settings()]. When an existing landscape is opened, settings
#'   given here replace the stored ones; without this argument the stored settings are kept.
#' @return An object of class `kinos_landscape`.
#' @examples
#' \dontrun{
#' ls <- kinos_landscape("kilpisjarvi", snowman_dir = "/scratch/snow/landsat")
#' # outputs in /scratch/snow/landsat/kilpisjarvi/kinos/
#' ls
#' }
#' @export
kinos_landscape <- function(site_name, snowman_dir, out_dir = NULL, aoi = NULL,
                            settings = kinos_settings()) {
  if (missing(snowman_dir) && is.null(out_dir)) stop("Give snowman_dir (or out_dir of an existing landscape)")
  same <- !is.null(out_dir) && !missing(snowman_dir) &&
    normalizePath(out_dir, mustWork = FALSE) == normalizePath(snowman_dir, mustWork = FALSE)
  dir <- if (is.null(out_dir) || same) file.path(snowman_dir, site_name, "kinos") else file.path(out_dir, site_name)
  rds <- file.path(dir, "kinos.rds")
  if (file.exists(rds)) {
    ls <- readRDS(rds)
    if (!missing(settings)) { ls$settings <- settings; save_landscape(ls) }
    if (!missing(snowman_dir) && normalizePath(snowman_dir, mustWork = FALSE) != ls$snowman_dir)
      warning("The landscape was created from another snowman folder (", ls$snowman_dir, "); it is kept")
    return(ls)
  }
  if (missing(snowman_dir)) stop("No landscape in ", dir, ": give snowman_dir to create it")
  site_dir <- file.path(snowman_dir, site_name)
  if (!dir.exists(site_dir)) stop("No snowman site folder ", site_dir)

  # snowman outputs
  cls_dir <- file.path(site_dir, "classifications")
  if (!dir.exists(cls_dir) || !length(list.files(cls_dir, pattern = "\\.tif$")))
    stop("No classified images in ", cls_dir, ": run snowman::classify_landsat() or classify_sentinel2() first")
  tab <- file.path(site_dir, "imagery", c("lss_final.csv", "s2s_final.csv"))
  tab <- tab[file.exists(tab)]
  if (!length(tab)) stop("No scene table (lss_final.csv or s2s_final.csv) in ", file.path(site_dir, "imagery"))
  if (length(tab) > 1) stop("Both Landsat and Sentinel-2 scene tables in ", file.path(site_dir, "imagery"))
  sensor <- if (basename(tab) == "lss_final.csv") "landsat" else "sentinel2"
  # snow variables: snow_variables.tif from calc_snow_variables() (snow_vars.tif: earlier, hand-saved name)
  cand <- file.path(site_dir, c("snow_variables.tif", "snow_vars.tif"))
  snow_vars <- cand[file.exists(cand)][1]
  if (is.na(snow_vars)) stop("No snow_variables.tif in ", site_dir, ": run snowman::calc_snow_variables() first")
  sv <- terra::rast(snow_vars)
  need <- c("scd", "elevation", "esalc")
  if (length(setdiff(need, names(sv))))
    stop("The snow variables raster lacks layer(s) ", paste(setdiff(need, names(sv)), collapse = ", "))

  # area of the landscape, in the CRS of the snow variables
  aoi <- if (is.null(aoi)) {
    e <- as.vector(terra::ext(sv))
    bb <- sf::st_bbox(c(xmin = e[["xmin"]], ymin = e[["ymin"]], xmax = e[["xmax"]], ymax = e[["ymax"]]),
                      crs = sf::st_crs(terra::crs(sv)))
    sf::st_as_sf(sf::st_as_sfc(bb))
  } else read_aoi(aoi, terra::crs(sv))

  ls <- structure(list(
    site_name = site_name,
    snowman_dir = normalizePath(snowman_dir, mustWork = FALSE),
    site_dir = normalizePath(site_dir, mustWork = FALSE),
    dir = normalizePath(dir, mustWork = FALSE),
    sensor = sensor,
    scene_table = normalizePath(tab, mustWork = FALSE),
    snow_vars = normalizePath(snow_vars, mustWork = FALSE),
    aoi = aoi,
    settings = settings,
    detected = list(),            # values detected per landscape (season regime, ...)
    steps = list(),               # finished steps and when
    created = Sys.time(),
    kinos_version = tryCatch(as.character(utils::packageVersion("kinos")), error = function(e) NA_character_)
  ), class = "kinos_landscape")
  dir.create(dir, recursive = TRUE, showWarnings = FALSE)
  save_landscape(ls)
  ls
}

#' Open a saved kinos landscape
#'
#' @param path The landscape folder (`<out_dir>/<site_name>`) or its `kinos.rds`.
#' @return An object of class `kinos_landscape`.
#' @export
load_landscape <- function(path) {
  f <- if (dir.exists(path)) file.path(path, "kinos.rds") else path
  if (!file.exists(f)) stop("No kinos landscape in ", path)
  ls <- readRDS(f)
  ls$dir <- normalizePath(dirname(f))       # the folder may have been moved
  ls
}

#' @export
print.kinos_landscape <- function(x, ...) {
  bb <- sf::st_bbox(x$aoi)
  cat("kinos landscape:", x$site_name, "\n")
  cat("  folder:   ", x$dir, "\n")
  cat("  snowman:  ", x$site_dir, " (", x$sensor, ")\n", sep = "")
  cat(sprintf("  area:      %.1f km2 (%s)\n", as.numeric(sum(sf::st_area(x$aoi))) / 1e6,
              sf::st_crs(x$aoi)$input %||% "unknown CRS"))
  cat("  weather:  ", x$settings$weather$source, "\n")
  st <- names(x$steps)
  cat("  done:     ", if (length(st)) paste(st, collapse = ", ") else "nothing yet", "\n")
  invisible(x)
}

# Save the landscape object into its folder
save_landscape <- function(ls) {
  write_atomic(ls, file.path(ls$dir, "kinos.rds"), function(x, f) saveRDS(x, f))
  invisible(ls)
}

# Path inside the landscape folder
lpath <- function(ls, ...) file.path(ls$dir, ...)

# results of a landscape: `results/` (created when written to)
rpath <- function(ls, ...) {
  p <- file.path(ls$dir, "results", ...)
  dir.create(dirname(p[1]), recursive = TRUE, showWarnings = FALSE)
  p
}
# a result to read: in `results/`, else where kinos kept it before (`old`, relative to the landscape)
rfile <- function(ls, ..., old = NULL) {
  p <- file.path(ls$dir, "results", ...)
  o <- file.path(ls$dir, if (is.null(old)) file.path(...) else old)
  ifelse(!file.exists(p) & file.exists(o), o, p)
}

# Record a finished step
mark_done <- function(ls, step, ...) {
  ls$steps[[step]] <- c(list(time = Sys.time(), kinos = kinos_build()), list(...))
  save_landscape(ls)
}

check_landscape <- function(ls) {
  if (!inherits(ls, "kinos_landscape")) stop("Give a landscape from kinos_landscape()")
  invisible(ls)
}

# Read an area of interest from sf, sfc, SpatVector or a file, as sf polygons in `crs`
read_aoi <- function(aoi, crs = NULL) {
  if (is.character(aoi)) aoi <- sf::st_read(aoi, quiet = TRUE)
  if (inherits(aoi, "SpatVector")) aoi <- sf::st_as_sf(aoi)
  if (inherits(aoi, "sfc")) aoi <- sf::st_as_sf(aoi)
  if (!inherits(aoi, "sf")) stop("aoi must be sf, sfc, SpatVector or a vector file")
  if (is.na(sf::st_crs(aoi))) stop("aoi has no coordinate reference system")
  if (!all(sf::st_geometry_type(aoi) %in% c("POLYGON", "MULTIPOLYGON"))) stop("aoi must be polygons")
  aoi <- sf::st_as_sf(sf::st_union(sf::st_geometry(aoi)))
  if (!is.null(crs)) aoi <- sf::st_transform(aoi, sf::st_crs(crs))
  aoi
}

# Installed kinos version and, when installed from GitHub (remotes, pak), its commit: which code made a
# step, recorded in each step of the landscape
kinos_build <- function() {
  d <- tryCatch(utils::packageDescription("kinos"), error = function(e) NULL)
  if (!is.list(d)) return(NA_character_)
  sha <- d$RemoteSha %||% d$GithubSHA1
  paste0(d$Version, if (!is.null(sha)) paste0(" (", substr(sha, 1, 7), ")"))
}
