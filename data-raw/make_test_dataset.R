# ==========================================================================
# make_test_dataset.R
#
# Builds a small test dataset of a few landscapes for developing kinos (scene geolocation checks, the
# ported snowpix steps), to be shared outside Roihu. Per landscape it copies, cropped to a window:
#   snowman/<site>/imagery/        raw Landsat images (all bands) + scene tables (lss_*.csv)
#   snowman/<site>/classifications/ classified images (class + class probabilities)
#   snowman/<site>/predictors/     predictor rasters (DEM, medians, ...)
#   snowman/<site>/snow_vars.tif   multi-year snow variables
# and, when available:
#   snowpix/<site>/                outputs of an earlier snowpix run (for checking the kinos port)
#   ruska/<site>_geometry.csv      ruska's geometry check of the same scenes
#   weather/<site>_era5_daily.csv.gz  daily ERA5 of the cells around the landscape from the raster archive
#   labels/<site>_scenes.csv       one row per scene, with a column known_bad to fill in by hand
# The window is placed where the multi-year snow-cover duration varies most (snow patches), so that
# geolocation errors show. Use on Roihu:
#   source("https://raw.githubusercontent.com/poniitty/kinos/main/data-raw/make_test_dataset.R")
#   make_test_dataset(sites, out_dir = "/scratch/.../kinos_testdata")
# where sites is a data.frame as in the example at the end of this file.
# ==========================================================================
library(terra)

# ---- helpers ------------------------------------------------------------------------------------
# window of crop_km where the snow-cover duration varies most (standard deviation in the window)
# (or, with center = c(lon, lat), a window of crop_km around that point, kept inside the landscape)
pick_window <- function(sv, crop_km, center = NULL) {
  if (is.null(crop_km)) return(ext(sv))
  n <- round(crop_km * 1000 / res(sv)[1])
  if (n >= min(nrow(sv), ncol(sv))) return(ext(sv))
  if (!is.null(center) && all(is.finite(center))) {
    c0 <- crds(project(vect(matrix(center, 1), crs = "EPSG:4326"), crs(sv)))[1, ]
    half <- (n * res(sv)[1]) / 2
    c0[1] <- min(max(c0[1], xmin(sv) + half), xmax(sv) - half)
    c0[2] <- min(max(c0[2], ymin(sv) + half), ymax(sv) - half)
    return(align(ext(c0[1] - half, c0[1] + half, c0[2] - half, c0[2] + half), sv, snap = "near"))
  }
  scd <- sv[["scd"]]
  f <- max(1, floor(n / 8))                            # coarse grid for the search
  a <- aggregate(scd, f, mean, na.rm = TRUE)
  k <- round(n / f); if (k %% 2 == 0) k <- k + 1
  s <- focal(a, w = matrix(1, k, k), fun = sd, na.rm = TRUE)
  # keep the window inside the landscape
  half <- (n * res(sv)[1]) / 2
  xy <- xyFromCell(s, seq_len(ncell(s)))
  inside <- xy[, 1] - half >= xmin(sv) & xy[, 1] + half <= xmax(sv) &
            xy[, 2] - half >= ymin(sv) & xy[, 2] + half <= ymax(sv)
  v <- values(s, mat = FALSE); v[!inside] <- NA
  c0 <- xy[which.max(v), ]
  e <- ext(c0[1] - half, c0[1] + half, c0[2] - half, c0[2] + half)
  align(e, sv, snap = "near")
}

crop_write <- function(f_in, f_out, e, datatype = NULL) {
  if (file.exists(f_out)) return(f_out)                    # done in an earlier run
  r <- terra::rast(f_in)
  rc <- terra::crop(r, terra::ext(e), snap = "near")
  dt <- if (is.null(datatype)) terra::datatype(r)[1] else datatype
  tmp <- sub("\\.tif$", ".part.tif", f_out)               # a stopped run leaves no half-written file
  # The "no data" value of the source file is kept. terra's own for INT2U is 65535, the value of saturated pixels in
  # Landsat images: up to two thirds of the snow in TM and ETM+ images lost its blue band that way.
  na <- grep("NoData Value=", terra::describe(f_in), value = TRUE)
  na <- if (length(na)) suppressWarnings(as.numeric(sub(".*NoData Value=", "", na[1]))) else NA
  args <- list(rc, tmp, overwrite = TRUE, datatype = dt, gdal = c("COMPRESS=DEFLATE", "PREDICTOR=2"))
  do.call(terra::writeRaster, if (is.finite(na)) c(args, NAflag = na) else args)
  file.rename(tmp, f_out)
  f_out
}

# Apply fun to every element of xs on `cores` separate R processes (not forks: forking an RStudio
# session that has used terra/GDAL can hang), in batches with progress messages
par_map <- function(xs, fun, cores, label, ...) {
  if (!length(xs)) return(list())
  Sys.setenv(OMP_NUM_THREADS = "1", OMP_PROC_BIND = "false")   # one thread per worker, no core pinning
  if (cores <= 1) {
    return(lapply(seq_along(xs), function(k) {
      if (k %% 100 == 0) message("  ", label, ": ", k, " / ", length(xs))
      fun(xs[[k]], ...)
    }))
  }
  environment(fun) <- globalenv()        # send only the function and its arguments to the workers
  cl <- parallel::makeCluster(min(cores, length(xs)))
  on.exit(parallel::stopCluster(cl))
  parallel::clusterEvalQ(cl, { library(terra); terraOptions(progress = 0); NULL })
  parallel::clusterExport(cl, c("crop_write"), envir = environment(crop_write))
  out <- list()
  batches <- split(seq_along(xs), ceiling(seq_along(xs) / (20 * cores)))
  for (b in batches) {
    out <- c(out, parallel::parLapplyLB(cl, xs[b], fun, ...))
    message("  ", label, ": ", max(b), " / ", length(xs), "  ", format(Sys.time(), "%H:%M:%S"))
  }
  out
}
`%||%` <- function(a, b) if (is.null(a) || all(is.na(a))) b else a

# ---- main ---------------------------------------------------------------------------------------
# sites: data.frame with columns site, snowman_dir, and optionally kinos_dir (kinos out_dir, if not
#   the default <snowman site>/kinos/; its weather is copied), snowpix_dir, ruska_geometry (NA where missing),
#   lon, lat (centre of the window; NA = where the snow-cover duration varies most)
# kinos_outputs: also copy the small outputs of the kinos run (observations, scene and pixel tables,
#   results tables, annual series, model files; not the daily stacks, features.rds or maps)
# era_dir / era_vars: optional daily ERA5 raster archive (NULL = skip)
make_test_dataset <- function(sites, out_dir, crop_km = 8, raw_images = TRUE, cores = 8,
                              era_dir = NULL, era_vars = NULL, era_buffer_deg = 0.3, kinos_outputs = FALSE) {
for (cl in c("kinos_dir", "snowpix_dir", "ruska_geometry", "lon", "lat")) if (!cl %in% names(sites)) sites[[cl]] <- NA
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
for (i in seq_len(nrow(sites))) {
  site <- sites$site[i]
  sd_in <- file.path(sites$snowman_dir[i], site)
  sd_out <- file.path(out_dir, "snowman", site)
  message("\n== ", site)
  svf <- file.path(sd_in, c("snow_variables.tif", "snow_vars.tif"))
  svf <- svf[file.exists(svf)][1]
  if (is.na(svf)) stop("No snow_vars.tif / snow_variables.tif in ", sd_in)
  sv <- rast(svf)
  e <- pick_window(sv, crop_km, c(sites$lon[i], sites$lat[i]))
  message("window: ", paste(round(as.vector(e)), collapse = ", "), " (", crs(sv, describe = TRUE)$code, ")")
  for (d in c("imagery", "classifications", "predictors")) dir.create(file.path(sd_out, d), recursive = TRUE, showWarnings = FALSE)
  crop_write(svf, file.path(sd_out, "snow_vars.tif"), e, "FLT4S")
  writeVector(vect(e, crs = crs(sv)), file.path(out_dir, paste0(site, "_window.gpkg")), overwrite = TRUE)

  # scene tables
  csvs <- list.files(file.path(sd_in, "imagery"), pattern = "\\.csv$", full.names = TRUE)
  file.copy(csvs, file.path(sd_out, "imagery"), overwrite = TRUE)

  # predictors, classifications, raw images
  jobs <- list(
    predictors = list.files(file.path(sd_in, "predictors"), pattern = "\\.tif$", full.names = TRUE),
    classifications = list.files(file.path(sd_in, "classifications"), pattern = "\\.tif$", full.names = TRUE),
    imagery = if (raw_images) list.files(file.path(sd_in, "imagery"), pattern = "GMT\\.tif$", full.names = TRUE) else character(0))
  for (d in names(jobs)) {
    fs <- jobs[[d]]
    message(d, ": ", length(fs), " files")
    if (!length(fs)) next
    res <- par_map(fs, function(f, out_d, e, dt) tryCatch(
      crop_write(f, file.path(out_d, basename(f)), e, dt),
      error = function(err) paste("ERROR", basename(f), conditionMessage(err))),
      cores = cores, label = d, out_d = file.path(sd_out, d), e = as.vector(e),
      dt = if (d == "classifications") "INT1U" else NULL)
    bad <- grep("^ERROR", unlist(res), value = TRUE)
    if (length(bad)) message("  ", length(bad), " failed, e.g. ", bad[1])
  }

  # kinos weather of the landscape
  kd <- c(file.path(sd_in, "kinos"), if (!is.na(sites$kinos_dir[i])) file.path(sites$kinos_dir[i], site))
  kd <- kd[dir.exists(file.path(kd, "weather"))][1]
  if (!is.na(kd)) {
    wo <- file.path(out_dir, "kinos", site); dir.create(wo, recursive = TRUE, showWarnings = FALSE)
    file.copy(file.path(kd, "weather"), wo, recursive = TRUE)
    file.copy(file.path(kd, "kinos.rds"), wo)
    message("kinos weather copied")
    if (kinos_outputs) {
      fs <- list.files(kd, recursive = TRUE, all.files = FALSE)
      fs <- fs[!grepl("^(daily|weather|maps|results/maps|summary/maps)/|^features\\.rds$|\\.tif$|\\.png$|\\.pdf$", fs)]
      fs <- fs[file.size(file.path(kd, fs)) < 100e6]
      for (f in fs) {
        dir.create(dirname(file.path(wo, f)), recursive = TRUE, showWarnings = FALSE)
        file.copy(file.path(kd, f), file.path(wo, f), overwrite = TRUE)
      }
      message("kinos outputs: ", length(fs), " files, ", round(sum(file.size(file.path(kd, fs))) / 1e6), " MB")
    }
  }

  # earlier snowpix run: the small tables and objects (not the maps)
  if (!is.na(sites$snowpix_dir[i]) && dir.exists(sites$snowpix_dir[i])) {
    po <- file.path(out_dir, "snowpix", site); dir.create(po, recursive = TRUE, showWarnings = FALSE)
    fs <- list.files(sites$snowpix_dir[i], pattern = "\\.(rds|csv)$", full.names = TRUE)
    file.copy(fs, po, overwrite = TRUE)
    message("snowpix: ", length(fs), " files")
  }
  # ruska geometry check
  if (!is.na(sites$ruska_geometry[i]) && file.exists(sites$ruska_geometry[i])) {
    dir.create(file.path(out_dir, "ruska"), showWarnings = FALSE)
    file.copy(sites$ruska_geometry[i], file.path(out_dir, "ruska", paste0(site, "_geometry.csv")), overwrite = TRUE)
  }

  # scene list to label by hand (known_bad: TRUE / FALSE / empty = unknown)
  tab <- list.files(file.path(sd_out, "imagery"), pattern = "^(lss|s2s)_final\\.csv$", full.names = TRUE)[1]
  if (!is.na(tab)) {
    sc <- read.csv(tab)
    lab <- data.frame(file = sc$file, date = sc$date,
                      tier = ifelse(grepl("_T2_", sc$file), "T2", ifelse(grepl("_T1_", sc$file), "T1", NA)),
                      known_bad = NA, note = "")
    if (!is.na(sites$ruska_geometry[i]) && file.exists(sites$ruska_geometry[i])) {
      g <- read.csv(sites$ruska_geometry[i])
      key <- intersect(c("file", "layer"), names(g))[1]
      if (!is.na(key) && "ok" %in% names(g)) lab$ruska_ok <- g$ok[match(sub("\\.tif$", "", lab$file), sub("\\.tif$", "", g[[key]]))]
    }
    dir.create(file.path(out_dir, "labels"), showWarnings = FALSE)
    write.csv(lab, file.path(out_dir, "labels", paste0(site, "_scenes.csv")), row.names = FALSE)
  }

  # daily ERA5 of the cells around the window
  if (!is.null(era_dir) && !is.null(era_vars) && dir.exists(era_dir)) {
    ll <- project(as.polygons(e, crs = crs(sv)), "EPSG:4326")
    b <- ext(ll) + era_buffer_deg
    out <- NULL
    for (v in names(era_vars)) {
      fs <- list.files(era_dir, pattern = paste0("^ERA5_daily_", era_vars[[v]]$pattern, "_[0-9]{4}.*\\.tif$"), full.names = TRUE)
      if (!length(fs)) { message("ERA5 ", v, ": no files"); next }
      x <- do.call(rbind, par_map(fs, function(f, b, v, era_vars) {
        library(terra)
        b <- ext(b)
        r <- rast(f)
        bb <- if (xmax(r) > 180.5) { b2 <- b; if (xmin(b2) < 0) b2 <- ext(xmin(b) + 360, xmax(b) + 360, ymin(b), ymax(b)); b2 } else b
        rc <- crop(r, bb, snap = "out")
        xy <- xyFromCell(rc, seq_len(ncell(rc)))
        vals <- values(rc, mat = TRUE)                      # cells x days
        dts <- time(rc); if (all(is.na(dts))) dts <- as.Date(substr(gsub("[^0-9]", "", names(rc)), 1, 8), "%Y%m%d")
        data.frame(lon = rep(round(ifelse(xy[, 1] > 180, xy[, 1] - 360, xy[, 1]), 3), times = length(dts)),
                   lat = rep(round(xy[, 2], 3), times = length(dts)),
                   date = rep(as.Date(dts), each = nrow(xy)),
                   value = as.vector(vals) * era_vars[[v]]$scale + era_vars[[v]]$offset)
      }, cores = cores, label = paste("ERA5", v), b = as.vector(b), v = v, era_vars = era_vars))
      names(x)[4] <- v
      out <- if (is.null(out)) x else merge(out, x, by = c("lon", "lat", "date"), all = TRUE)
      message("ERA5 ", v, ": ", length(fs), " years")
    }
    if (!is.null(out)) {
      dir.create(file.path(out_dir, "weather"), showWarnings = FALSE)
      con <- gzfile(file.path(out_dir, "weather", paste0(site, "_era5_daily.csv.gz")), "w")
      write.csv(out[order(out$lon, out$lat, out$date), ], con, row.names = FALSE); close(con)
    }
  }
}

# ---- size and archive ---------------------------------------------------------------------------
fs <- list.files(out_dir, recursive = TRUE, full.names = TRUE)
message("\n", length(fs), " files, ", round(sum(file.size(fs)) / 1e6), " MB")
tb <- paste0(out_dir, ".tar.gz")
old <- setwd(dirname(out_dir))
utils::tar(tb, basename(out_dir), compression = "gzip")
setwd(old)
message("Archive: ", tb, " (", round(file.size(tb) / 1e6), " MB)")
invisible(tb)
}

# ---- example --------------------------------------------------------------------------------------
if (FALSE) {
# settings -----------------------------------------------------------------------------------
sites <- data.frame(
  site        = c("kilpisjarvi", "svalbard"),                    # snowman site folder names
  snowman_dir = c("/scratch/project_XXXX/snowman/landsat",        # snowman base directory of each site
                  "/scratch/project_XXXX/snowman/landsat"),
  lon = c(NA, NA), lat = c(NA, NA),  # optional: window centre (NA: where the snow-cover duration varies most)
  snowpix_dir = c(NA, NA),       # optional: folder of an earlier snowpix run of the site (e.g. .../landscape_123)
  ruska_geometry = c(NA, NA)     # optional: ruska's geometry.csv for the same site
)
out_dir   <- "/scratch/project_XXXX/kinos_testdata"
crop_km   <- 8          # window size (km); NULL = the whole landscape
raw_images <- TRUE      # copy the raw images (the largest part; FALSE = classifications only)
cores     <- 8

# optional: daily ERA5 rasters (one GeoTIFF per variable and year, a layer per day); NULL = skip
era_dir  <- "/scratch/project_2007415/microclim_topo/CLIMATE/ERA5_daily/"
era_vars <- list(       # stored value * scale + offset = T degC, P mm/day, SW W/m2
  T  = list(pattern = "2m_temperature", scale = 0.1, offset = -273.15),
  P  = list(pattern = "total_precipitation", scale = 0.01, offset = 0),
  SW = list(pattern = "surface_net_solar_radiation", scale = 360 / 86400, offset = 0),
  SWdown = list(pattern = "surface_solar_radiation_downwards", scale = 360 / 86400, offset = 0)  # if in the archive
)
era_buffer_deg <- 0.3   # cells within this distance (degrees) of the window
make_test_dataset(sites, out_dir, crop_km = crop_km, raw_images = raw_images, cores = cores,
                  era_dir = era_dir, era_vars = era_vars)
}
