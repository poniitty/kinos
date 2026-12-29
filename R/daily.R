# Daily snow probabilities per pixel and hydrological year ------------------------------------------------
#
# Stored compactly in `daily/<series>_<year>.rds`: a raw vector of pixel x day (366 days of the
# hydrological year) holding the probability in percent (0-100), 255 for days that do not exist.
# About 0.37 MB per year at 1000 pixels before compression.
#   recon: the image-anchored reconstruction (written by reconstruct_snow())
#   model: the model alone with the full model (written by model_daily(), every hindcast year)

daily_file <- function(dir, series, y) file.path(dir, "daily", sprintf("%s_%d.rds", series, y))

store_daily <- function(dir, series, y, P) {
  dir.create(file.path(dir, "daily"), showWarnings = FALSE)
  v <- as.integer(round(100 * P)); v[is.na(v)] <- 255L
  r <- as.raw(v); dim(r) <- dim(P)
  f <- daily_file(dir, series, y)
  saveRDS(r, paste0(f, ".part"), compress = "xz")
  file.rename(paste0(f, ".part"), f)
  invisible(f)
}

# daily probabilities (pixel x 366, NA beyond the year's end) of one year, or NULL
read_daily <- function(ls, series, y) {
  f <- daily_file(ls$dir, series, y)
  if (!file.exists(f)) return(NULL)
  r <- readRDS(f)
  v <- as.integer(r); v[v == 255L] <- NA
  matrix(v / 100, nrow(r), ncol(r))
}

daily_years <- function(ls, series) {
  f <- list.files(file.path(ls$dir, "daily"), pattern = sprintf("^%s_[0-9]{4}\\.rds$", series))
  sort(as.integer(sub(".*_([0-9]{4})\\.rds$", "\\1", f)))
}

# removes the stored years of a series before they are made again: those of an earlier model or reconstruction
# (other pixels, other years with images) would otherwise be read with the new ones
clear_daily <- function(ls, series) unlink(daily_file(ls$dir, series, daily_years(ls, series)))

#' Daily snow probabilities of the model for every hindcast year
#'
#' Runs the full daily model of [fit_snow_model()] (not the cross-fitted fold models) over all hindcast
#' years and stores the daily snow probability of every pixel in `daily/model_<year>.rds` (percent,
#' compressed; read them with [read_daily_snow()]). The image-anchored daily probabilities are written
#' by [reconstruct_snow()] (`daily/recon_<year>.rds`). Both feed [landscape_snow()] and
#' [thermal_exposure()]. Years already stored are skipped unless `redo`; those of an earlier model are gone,
#' as [fit_snow_model()] removes them.
#'
#' @param ls A landscape after [fit_snow_model()].
#' @param years Optional hydrological years (default: all hindcast years).
#' @param redo Recompute stored years.
#' @return The landscape, invisibly.
#' @export
model_daily <- function(ls, years = NULL, redo = FALSE) {
  check_landscape(ls)
  kit <- rerun_kit(ls)
  sw <- kit$weather_settings; hs <- kit$hydro_start_month
  W <- make_weather(kit$weather_daily, kit$bands, kit$z_ref, kit$lat, sw)
  px <- kit$pixels
  pb <- pixel_bucket(W$raw$snowf, W$raw$abl %||% W$raw$pdd, px$band, kit$bucket_full$m, kit$bucket_full$f)
  hy <- hindcast_years(kit$weather_daily$date, hs, sw$spinup_days)
  years <- years %||% seq(hy[1], hy[2])
  years <- years[years >= hy[1] & years <= hy[2]]
  if (!redo) years <- years[!file.exists(daily_file(ls$dir, "model", years))]
  if (!length(years)) { msg("%s: model daily probabilities already stored", ls$site_name); return(invisible(ls)) }
  t0 <- Sys.time()
  for (y in years) {
    E <- model_curve_year(y, W, px, kit$clim_full, pb, kit$model, hs, NA_integer_, NULL)
    store_daily(ls$dir, "model", y, stats::plogis(E))
  }
  msg("%s: model daily probabilities of %d year(s) stored (%.1f min)", ls$site_name, length(years),
      as.numeric(difftime(Sys.time(), t0, units = "mins")))
  invisible(mark_done(ls, "model_daily", n = length(years)))
}

#' Read stored daily snow probabilities
#'
#' @param ls A landscape.
#' @param series `"recon"` (image-anchored, from [reconstruct_snow()]) or `"model"` (from [model_daily()]).
#' @param year A hydrological year.
#' @return A matrix pixel (rows, as in [read_pixels()]) x day of the hydrological year (366 columns,
#'   `NA` past the end of a 365-day year) of snow probabilities, or NULL if not stored. Column 1 is the
#'   first day of the hydrological year (see `results/diagnostics/season.csv` for its month).
#' @export
read_daily_snow <- function(ls, series = c("recon", "model"), year) {
  read_daily(ls, match.arg(series), year)
}
