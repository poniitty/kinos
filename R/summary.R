# Packaged outputs ------------------------------------------------------------------------------------------

kn_row <- function(section, metric, value, unit = "", series = "", first = NA, last = NA, description = "") {
  data.frame(section = section, metric = metric, value = if (is.null(value) || !length(value)) NA_real_ else as.numeric(value)[1],
             unit = unit, series = series, first = first, last = last, description = description)
}

#' Key numbers, tables and a guide to the outputs of a landscape
#'
#' Gathers the results of a landscape into `summary/` in its folder:
#' * `key_numbers.csv`: one row per number (section, metric, value, unit, series, period, description),
#'   the same layout for every landscape, so that [collect_summaries()] can stack hundreds of them;
#' * `pixels.csv.gz`: one row per sampled pixel with its position, terrain and land cover, mean snow,
#'   trends, climate controls, thermal exposure and variability (whatever has been computed);
#' * `landscape_annual.csv`: the landscape-scale snow cover per year (see [landscape_snow()]);
#' * `README.md`: what each output of the landscape folder holds, with units.
#'
#' Run the analyses first ([landscape_snow()], [climate_controls()], [thermal_exposure()],
#' [change_controls()]); those not run are left out. Nothing large is copied: maps and daily data stay
#' where they are and are described in the README.
#'
#' @param ls A landscape after [snow_trends()].
#' @return The key numbers (data frame), invisibly.
#' @export
kinos_summary <- function(ls) {
  check_landscape(ls)
  d <- lpath(ls, "summary"); dir.create(d, showWarnings = FALSE)
  a <- function(f) { p <- lpath(ls, "analyses", f); if (file.exists(p)) read_csv_any(p) else NULL }
  px <- read_pixels(ls); w <- design_weights(px)
  info <- ls$detected$info; ssn <- season_of(ls)
  kn <- list()
  add <- function(...) kn[[length(kn) + 1]] <<- kn_row(...)

  # ---- the landscape
  add("landscape", "latitude", info$lat, "deg")
  add("landscape", "longitude", info$lon, "deg")
  add("landscape", "area", info$n_valid * 900 / 1e6, "km2", description = "land area analysed (30 m cells after masking)")
  add("landscape", "mean_elevation", info$mean_elev, "m")
  add("landscape", "elevation_p05", stats::quantile(px$elev, 0.05), "m", description = "5th percentile of the sampled pixels")
  add("landscape", "elevation_p95", stats::quantile(px$elev, 0.95), "m")
  add("landscape", "n_pixels", nrow(px), "", description = "sampled pixels")
  add("landscape", "hydro_year_start_month", ssn$start, "month", description = paste("season regime:", ssn$regime))
  sc <- if (file.exists(lpath(ls, "scenes.rds"))) readRDS(lpath(ls, "scenes.rds")) else NULL
  if (!is.null(sc)) add("landscape", "n_scenes", sum(sc$keep), "", description = "images used")
  cv <- if (file.exists(lpath(ls, "model", "cv.csv"))) read_csv_any(lpath(ls, "model", "cv.csv")) else NULL
  if (!is.null(cv)) {
    add("model", "brier_oof", cv$brier[cv$years == "all"], "", description = "out-of-fold Brier score of the daily model")
    add("model", "skill_oof", cv$skill[cv$years == "all"], "", description = "Brier skill against the pixel climatology")
  }

  # ---- pixel trends (design-weighted landscape means)
  pt <- if (file.exists(lpath(ls, "pixel_trends.csv"))) read_csv_any(lpath(ls, "pixel_trends.csv")) else NULL
  if (!is.null(pt)) {
    wi <- w[match(pt$pix, px$pix)]
    for (sr in c("combined", "recon")) for (v in c("sdd", "onset", "scd")) {
      mc <- paste0(v, "_", sr, "_mean"); tc <- paste0(v, "_", sr, "_trend"); uc <- paste0(v, "_", sr, "_usable")
      if (!all(c(mc, tc) %in% names(pt))) next
      use <- if (uc %in% names(pt)) as.logical(pt[[uc]]) %in% TRUE else rep(TRUE, nrow(pt))
      add("pixel_trends", paste0(v, "_mean"), stats::weighted.mean(pt[[mc]][use], wi[use], na.rm = TRUE), "day", sr,
          description = c(sdd = "melt-out day of the hydrological year", onset = "snow onset day of the hydrological year",
                          scd = "snow-covered days")[[v]])
      add("pixel_trends", paste0(v, "_trend"), stats::weighted.mean(pt[[tc]][use], wi[use], na.rm = TRUE), "day/decade", sr,
          description = "design-weighted mean of the pixel trends (pixels where the metric is usable)")
      tt <- pt[[tc]][use]
      add("pixel_trends", paste0(v, "_trend_p10"), stats::quantile(tt, 0.1, na.rm = TRUE), "day/decade", sr,
          description = "10th percentile of the pixel trends (within-landscape spread)")
      add("pixel_trends", paste0(v, "_trend_p90"), stats::quantile(tt, 0.9, na.rm = TRUE), "day/decade", sr)
    }
  }

  # ---- landscape snow cover
  lt <- a("landscape_trends.csv")
  if (!is.null(lt)) for (i in seq_len(nrow(lt))) if (lt$series[i] %in% c("combined", "recon") &&
                                                     !grepl("^cover_", lt$metric[i]) || lt$series[i] == "combined") {
    add("landscape_snow", paste0(lt$metric[i], "_mean"), lt$mean[i], lt$unit[i], lt$series[i], lt$first[i], lt$last[i])
    add("landscape_snow", paste0(lt$metric[i], "_trend"), lt$trend_per_decade[i], paste0(lt$unit[i], "/decade"),
        lt$series[i], lt$first[i], lt$last[i])
  }

  # ---- climate controls
  cc <- a("climate_controls_summary.csv")
  if (!is.null(cc)) for (v in setdiff(names(cc), c("series", "first", "last", "n_pixels")))
    add("climate_controls", v, cc[[v]], if (grepl("share|r2", v)) "share" else if (grepl("trend|contrib", v)) "per decade" else "",
        cc$series, cc$first, cc$last)
  ccr <- a("climate_controls_relations.csv")
  if (!is.null(ccr)) for (resp in c("winter_share", "temperature_share")) {
    r <- ccr[ccr$response == resp, ]
    for (pr in c("elevation", "mean_scd")) if (pr %in% r$predictor)
      add("climate_controls", paste0(resp, "_vs_", pr), r$coef_per_sd[r$predictor == pr], "share per SD", cc$series %||% "",
          description = "partial relation across pixels (standardised predictor)")
  }

  # ---- thermal exposure
  for (sr in c("recon", "model")) {
    ex <- a(sprintf("exposure_summary_%s.csv", sr))
    if (is.null(ex)) next
    for (v in setdiff(names(ex), c("series", "first", "last", "n_years")))
      add("thermal_exposure", v, ex[[v]], if (grepl("sw", v)) "MJ m-2" else if (grepl("days", v)) "day" else "degree day",
          sr, ex$first, ex$last)
  }

  # ---- where change and variability are largest
  cr <- a("change_relations.csv")
  if (!is.null(cr)) for (resp in unique(cr$response)) {
    r <- cr[cr$response == resp, ]
    add("change_controls", paste0(resp, "_r2"), r$r2[1], "share", description = "variance explained across pixels by terrain and mean snow")
    j <- which.max(r$partial_r2)
    add("change_controls", paste0(resp, "_top_predictor_partial_r2"), r$partial_r2[j], "share", description = r$predictor[j])
  }

  kn <- do.call(rbind, kn)
  kn <- cbind(site = ls$site_name, kn)
  utils::write.csv(kn, file.path(d, "key_numbers.csv"), row.names = FALSE)

  # ---- one table of the pixels
  tab <- px[, intersect(c("pix", "type", "point_id", "x", "y", "elev", "slope", "northness", "eastness", "rad_may",
                          "tpi_s", "tpi_l", "scd", "esalc", "stratum", "cluster", "design_w"), names(px))]
  names(tab)[names(tab) == "scd"] <- "scd_snowman"
  join <- function(tab, x, prefix, drop = c("weight", "cluster", "elevation")) {
    if (is.null(x)) return(tab)
    x <- x[, setdiff(names(x), drop), drop = FALSE]
    names(x)[names(x) != "pix"] <- paste0(prefix, names(x)[names(x) != "pix"])
    merge(tab, x, by = "pix", all.x = TRUE)
  }
  if (!is.null(pt)) tab <- join(tab, pt, "", drop = c("x", "y", "elev"))
  tab <- join(tab, a("climate_controls_pixels.csv"), "cc_", drop = c("weight", "cluster", "elevation", "mean_scd"))
  tab <- join(tab, a("exposure_pixels_recon.csv"), "exp_recon_")
  tab <- join(tab, a("exposure_pixels_model.csv"), "exp_model_")
  tab <- join(tab, a("change_pixels.csv"), "chg_", drop = c("weight", "cluster", "elevation", "slope", "northness", "eastness",
                                                           "tpi_150m", "tpi_1km", "radiation_index"))
  num <- vapply(tab, is.numeric, logical(1)); tab[num] <- lapply(tab[num], function(v) signif(v, 5))
  write_csv_gz(tab[order(tab$pix), ], file.path(d, "pixels.csv.gz"))
  la <- a("landscape_annual.csv")
  if (!is.null(la)) utils::write.csv(la, file.path(d, "landscape_annual.csv"), row.names = FALSE)

  write_readme(ls, d, kn)
  msg("%s: summary written (%d key numbers, %d pixels) to %s", ls$site_name, nrow(kn), nrow(tab), d)
  mark_done(ls, "summary")
  invisible(kn)
}

write_readme <- function(ls, d, kn) {
  ex <- function(p) file.exists(lpath(ls, p))
  rel <- function(p) if (ex(p)) sprintf("`%s`", p) else NULL
  lines <- c(
    sprintf("# kinos outputs: %s", ls$site_name), "",
    sprintf("Written %s by kinos %s. All days are days of the hydrological year (day 1 = 1 %s) unless said otherwise.",
            format(Sys.time(), "%Y-%m-%d"), as.character(utils::packageVersion("kinos")), month.name[season_of(ls)$start]), "",
    "## Start here", "",
    "* `summary/key_numbers.csv`: the main numbers, one per row (section, metric, value, unit, series, first and last year, description). The same rows for every landscape: stack them with `collect_summaries()`.",
    "* `summary/pixels.csv.gz`: one row per sampled 30 m pixel: position (`x`, `y`, CRS of the landscape), terrain, mean snow, trends and the analyses below (columns prefixed `cc_` climate controls, `exp_recon_`/`exp_model_` thermal exposure, `chg_` change and variability). `design_w` weights the random pixels to the whole landscape (study points have none).",
    "* `summary/landscape_annual.csv`: snow cover of the whole landscape per year.", "",
    "Series: `recon` image-anchored reconstruction (Landsat years); `model` the daily model alone (every year with weather, consistent through time); `combined` the reconstruction extended back with the model, shifted by their mean difference.", "",
    "## Maps (30 m, `maps/`)", "",
    if (ex("maps")) paste0("* `maps/", list.files(lpath(ls, "maps"), pattern = "\\.tif$"), "`") else "* (not made)",
    "", "`<metric>_annual.tif`: one layer per hydrological year (melt-out `sdd`, `onset`, snow-covered days `scd`); `trends_<first>_<last>.tif`: trend layers (days per decade) and persistence class.", "",
    "## Analyses (`analyses/`)", "",
    "| File | Content |", "|---|---|",
    "| `landscape_daily.csv.gz` | share of the landscape snow-covered per day (`cover`), per series |",
    "| `landscape_annual.csv` | per year: `snow_days` (landscape mean), `melt90`/`melt50`/`melt10` (day the cover falls below 90/50/10 %), `onset50`, `min_cover` (end-of-summer snow) |",
    "| `landscape_monthly.csv`, `landscape_trends.csv` | monthly cover; trends per decade with AR(1)-adjusted SE |",
    "| `climate_controls_pixels.csv` | per pixel: melt-out regressed on accumulation snowfall and temperature, melt-period warmth and radiation (`b_` days per SD, `u_` per unit, `share_` Shapley shares of R2, `winter_share`, `temperature_share`, `contrib_` trend contributions in days per decade) |",
    "| `climate_controls_relations.csv`, `_bins.csv`, `_summary.csv` | the same related to terrain and mean snow across pixels; by quintiles; landscape means |",
    "| `exposure_*_<series>.csv` | degree days and radiation of the snow-free period; trend split into climate, snow and interaction parts |",
    "| `change_pixels.csv`, `change_relations.csv`, `change_rtm_check.csv` | trends and year-to-year variability per pixel; their relation to terrain and mean snow; regression-to-the-mean check |",
    "", "## Other files", "",
    "| File | Content |", "|---|---|",
    "| `annual_recon.csv.gz`, `annual_model.csv.gz` | melt-out, onset, snow days per pixel and year (read with `read_annual()`) |",
    "| `pixel_trends.csv` | trends per pixel and series |",
    "| `pixels.rds` | the sampled pixels (`read_pixels()`) |",
    "| `daily/` | daily snow probability per pixel (`read_daily_snow()`), compressed |",
    "| `model/` | daily model, cross-validation skill (`cv.csv`, `skill.csv`) |",
    "| `weather/` | ERA5-Land daily weather of the landscape |",
    "", "## Units", "",
    "Days; trends in days (or shares, degree days, MJ m-2) per decade. Degree days above 0 degC; radiation shortwave at the surface, terrain-corrected (beam on the slope, no cast shadows). Temperature downscaled with a constant lapse rate (no inversions).")
  writeLines(lines, file.path(d, "README.md"))
}

#' Stack the key numbers of many landscapes
#'
#' @param dirs Landscape folders (each with `summary/key_numbers.csv`), or a folder holding them.
#' @param wide Also return a wide table, one row per landscape.
#' @return The stacked key numbers (long), with attribute `wide` if asked.
#' @export
collect_summaries <- function(dirs, wide = TRUE) {
  if (length(dirs) == 1 && !file.exists(file.path(dirs, "summary", "key_numbers.csv")))
    dirs <- list.dirs(dirs, recursive = FALSE)
  f <- file.path(dirs, "summary", "key_numbers.csv"); f <- f[file.exists(f)]
  if (!length(f)) stop("No summary/key_numbers.csv found: run kinos_summary() first")
  kn <- do.call(rbind, lapply(f, read_csv_any))
  if (wide) {
    kn$key <- paste(kn$section, kn$metric, ifelse(nzchar(kn$series) & !is.na(kn$series), kn$series, ""), sep = ".")
    kn$key <- sub("\\.$", "", kn$key)
    wd <- stats::reshape(kn[, c("site", "key", "value")], idvar = "site", timevar = "key", direction = "wide")
    names(wd) <- sub("^value\\.", "", names(wd))
    attr(kn, "wide") <- wd
  }
  kn
}
