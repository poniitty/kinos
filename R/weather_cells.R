# Reanalysis grids and the selection of the weather cells of a landscape

# The weather sources that kinos downloads
weather_sources <- function() list(
  era5land = list(dataset = "reanalysis-era5-land-timeseries", start = as.Date("1950-01-01"),
                  res = 0.1, label = "ERA5-Land"),
  era5 = list(dataset = "reanalysis-era5-single-levels-timeseries", start = as.Date("1940-01-01"),
              res = 0.25, label = "ERA5")
)

#' Reanalysis grid of a weather source
#'
#' The fixed fields of the reanalysis grid that kinos needs to choose the weather cells of a
#' landscape: for ERA5-Land, which cells have data (land cells) and their elevation; for ERA5, the
#' land fraction and elevation of each cell. They are read from the package (`inst/extdata`), or
#' from the kinos cache; if neither has them, they are downloaded once from the Copernicus Climate
#' Data Store (one hour of data) and stored in the cache.
#'
#' @param source `"era5land"` or `"era5"`.
#' @return A SpatRaster (longitude/latitude, -180 to 180) with layers `land` (ERA5-Land: 1 where the
#'   cell has data, else NA; ERA5: land fraction 0-1) and `elev` (m, the reanalysis orography).
#' @export
era_grid <- function(source = c("era5land", "era5")) {
  source <- match.arg(source)
  f <- paste0(source, "_grid.tif")
  cand <- c(system.file("extdata", f, package = "kinos"), file.path(getOption("kinos.grid_dir", ""), f),
            file.path(kinos_cache(), "grids", f))
  cand <- cand[nzchar(cand) & file.exists(cand)]
  if (length(cand)) return(lon180(terra::rast(cand[1])))
  dest <- file.path(kinos_cache(), "grids", f)
  msg("Downloading the %s grid (land and elevation) once from the CDS", weather_sources()[[source]]$label)
  make_era_grid(source, dest)
  terra::rast(dest)
}

# A global grid in longitudes 0-360 turned to -180-180 (areas west of Greenwich would miss it otherwise)
lon180 <- function(r) {
  if (terra::xmax(r) > 180.5) {
    r <- terra::rotate(r)
    terra::crs(r) <- "EPSG:4326"
  }
  r
}

# Download one hour of the fields that define the grid and write the two-layer GeoTIFF `dest`.
# Also used by data-raw/era_grids.R to make the grids shipped with the package.
make_era_grid <- function(source, dest) {
  td <- tempfile("kinos_grid_"); dir.create(td); on.exit(unlink(td, recursive = TRUE))
  one_hour <- list(year = I("2020"), month = I("07"), day = I("01"), time = I("12:00"),
                   data_format = "netcdf", download_format = "unarchived")
  if (source == "era5land") {
    req <- list(dataset = "reanalysis-era5-land",
                inputs = c(list(variable = I(c("2m_temperature", "geopotential"))), one_hour))
  } else {
    req <- list(dataset = "reanalysis-era5-single-levels",
                inputs = c(list(product_type = I("reanalysis"), variable = I(c("land_sea_mask", "geopotential"))), one_hour))
  }
  nc <- file.path(td, "grid.nc")
  tasks <- data.frame(dest = nc, dataset = req$dataset)
  tasks$inputs <- list(req$inputs)
  res <- cds_run(tasks, file.path(td, "state.rds"), max_active = 1, poll = 10)
  if (res$status != "done") stop("Could not download the grid: ", res$msg)
  r <- read_nc_layers(nc)
  nm <- tolower(names(r))
  pick <- function(p) r[[grep(p, nm)[1]]]
  z <- pick("^z($|_)|geopotential")
  out <- if (source == "era5land") {
    t2 <- pick("t2m|2m_temperature")
    c(terra::ifel(is.na(t2), NA, 1), z / 9.80665)
  } else {
    c(pick("lsm|land_sea_mask"), z / 9.80665)
  }
  names(out) <- c("land", "elev")
  out <- lon180(out)
  terra::crs(out) <- "EPSG:4326"
  dir.create(dirname(dest), recursive = TRUE, showWarnings = FALSE)
  terra::writeRaster(out, dest, overwrite = TRUE,
                     datatype = if (source == "era5land") "INT2S" else "FLT4S",
                     gdal = c("COMPRESS=DEFLATE", "PREDICTOR=2"))
  invisible(dest)
}

# Read every variable of a NetCDF file (or of the NetCDF files in a zip) as layers
read_nc_layers <- function(f) {
  if (identical(rawToChar(readBin(f, "raw", 2)), "PK")) {
    td <- tempfile("kinos_zip_"); dir.create(td)
    fs <- utils::unzip(f, exdir = td)
    return(do.call(c, lapply(grep("\\.nc$", fs, value = TRUE), read_nc_layers)))
  }
  r <- terra::rast(f)
  if (terra::nlyr(r) > 0) names(r) <- sub("_.*$", "", names(r))
  r
}

# Weather cells of an area: the valid cells under the area (plus buffer_km), weighted by their
# overlap; if none, the n_nearest valid cells, weighted by inverse distance.
#   grid: SpatRaster with layers land and elev (era_grid()), lon/lat
#   min_land: minimum land value of a valid cell (ERA5-Land: the layer is 1 or NA)
# Returns a data.frame: cell_id, lon, lat, elev, land, weight, dist_km (from the area's centre)
select_cells <- function(aoi, grid, source, min_land = 0.5, n_nearest = 2, buffer_km = 0) {
  aoi <- read_aoi(aoi)
  if (buffer_km > 0) aoi <- sf::st_buffer(aoi, buffer_km * 1000)
  a <- sf::st_transform(aoi, 4326)
  ctr <- sf::st_coordinates(sf::st_centroid(sf::st_union(sf::st_geometry(a))))[1, ]
  # look only near the area
  bb <- sf::st_bbox(a)
  pad <- 3 * max(terra::res(grid))
  win <- terra::ext(bb[["xmin"]] - pad, bb[["xmax"]] + pad, bb[["ymin"]] - pad, bb[["ymax"]] + pad)
  if (is.null(terra::intersect(terra::ext(grid), win)))
    stop(sprintf("The area (lon %.2f to %.2f, lat %.2f to %.2f) is outside the %s grid (lon %.2f to %.2f, lat %.2f to %.2f): check the area's coordinate system",
                 bb[["xmin"]], bb[["xmax"]], bb[["ymin"]], bb[["ymax"]], source,
                 terra::xmin(grid), terra::xmax(grid), terra::ymin(grid), terra::ymax(grid)), call. = FALSE)
  g <- terra::crop(grid, win, snap = "out")
  ov <- terra::extract(g[["land"]], terra::vect(a), exact = TRUE, cells = TRUE)
  ov <- ov[!is.na(ov$cell), , drop = FALSE]
  land <- terra::values(g[["land"]], mat = FALSE)
  valid <- function(cells) !is.na(land[cells]) & land[cells] >= min_land
  cells <- ov$cell[ov$fraction > 0 & valid(ov$cell)]
  if (length(cells)) {
    frac <- tapply(ov$fraction, ov$cell, sum)[as.character(cells)]
    xy <- terra::xyFromCell(g, cells)
    w <- as.numeric(frac) * cos(xy[, 2] * pi / 180)
  } else {
    # nearest valid cells, searching wider if needed
    for (k in c(3, 10, 30)) {
      win <- terra::ext(ctr[1] - k * max(terra::res(grid)), ctr[1] + k * max(terra::res(grid)),
                        ctr[2] - k * max(terra::res(grid)), ctr[2] + k * max(terra::res(grid)))
      g <- terra::crop(grid, win, snap = "out")
      land <- terra::values(g[["land"]], mat = FALSE)
      cand <- which(valid(seq_along(land)))
      if (length(cand)) break
    }
    if (!length(cand)) stop("No valid ", source, " cell within ", 30 * max(terra::res(grid)), " degrees of the area")
    xy <- terra::xyFromCell(g, cand)
    d <- haversine_km(ctr[1], ctr[2], xy[, 1], xy[, 2])
    o <- utils::head(order(d), n_nearest)
    cells <- cand[o]; xy <- xy[o, , drop = FALSE]
    w <- 1 / pmax(d[o], 1)
  }
  d <- haversine_km(ctr[1], ctr[2], xy[, 1], xy[, 2])
  data.frame(cell_id = cell_id(source, xy[, 1], xy[, 2]), lon = round(xy[, 1], 4), lat = round(xy[, 2], 4),
             elev = terra::values(g[["elev"]], mat = FALSE)[cells],
             land = land[cells], weight = w / sum(w), dist_km = round(d, 1), row.names = NULL)
}

cell_id <- function(source, lon, lat) sprintf("%s_lat%.2f_lon%.2f", source, lat, lon)

haversine_km <- function(lon1, lat1, lon2, lat2) {
  r <- pi / 180
  a <- sin((lat2 - lat1) * r / 2)^2 + cos(lat1 * r) * cos(lat2 * r) * sin((lon2 - lon1) * r / 2)^2
  6371 * 2 * asin(pmin(1, sqrt(a)))
}
