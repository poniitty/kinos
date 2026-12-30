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
#' [wind_climate()], [snow_drivers()], optionally [map_summary()]); those not run are left out. Nothing large is copied: maps and daily data stay
#' where they are and are described in the README.
#'
#' @param ls A landscape after [snow_trends()].
#' @return The key numbers (data frame), invisibly.
#' @export
kinos_summary <- function(ls) {
  check_landscape(ls)
  d <- lpath(ls, "summary"); dir.create(d, showWarnings = FALSE)
  a <- function(f) { p <- rfile(ls, f, old = file.path("analyses", f)); if (file.exists(p)) read_csv_any(p) else NULL }
  px <- read_pixels(ls); w <- design_weights(px)
  info <- ls$detected$info; ssn <- season_of(ls)
  kn <- list()
  add <- function(...) kn[[length(kn) + 1]] <<- kn_row(...)

  # ---- the landscape
  add("landscape", "latitude", info$lat, "deg")
  add("landscape", "longitude", info$lon, "deg")
  add("landscape", "area", (info$n_cells %||% info$n_valid) * 900 / 1e6, "km2", description = "area of the landscape raster cells with data")
  add("landscape", "mean_elevation", info$mean_elev, "m")
  add("landscape", "elevation_p05", stats::quantile(px$elev, 0.05), "m", description = "5th percentile of the sampled pixels")
  add("landscape", "elevation_p95", stats::quantile(px$elev, 0.95), "m")
  add("landscape", "n_pixels", nrow(px), "", description = "sampled pixels")
  add("landscape", "hydro_year_start_month", ssn$start, "month", description = paste("season regime:", ssn$regime))
  sc <- if (file.exists(lpath(ls, "scenes.rds"))) readRDS(lpath(ls, "scenes.rds")) else NULL
  if (!is.null(sc)) {
    add("landscape", "n_scenes", sum(sc$keep), "", description = "images used")
    add("landscape", "n_scenes_classified", nrow(sc), "", description = "images classified by snowman (used or left out by kinos)")
    rm <- removed_scenes(ls)
    add("landscape", "n_scenes_removed_qc", length(rm), "", description = "used images later removed by the scene QC of the reconstruction")
  }
  fcv <- rfile(ls, "diagnostics", "model_cv.csv", old = file.path("model", "cv.csv"))
  cv <- if (file.exists(fcv)) read_csv_any(fcv) else NULL
  if (!is.null(cv)) {
    add("model", "brier_oof", cv$brier[cv$years == "all"], "", description = "out-of-fold Brier score of the daily model")
    add("model", "skill_oof", cv$skill[cv$years == "all"], "", description = "Brier skill against the pixel climatology")
  }
  # ---- what is reported (assess_reliability())
  rl <- a(file.path("diagnostics", "reliability.csv")); ry <- a(file.path("diagnostics", "reliability_years.csv"))
  if (!is.null(rl)) for (i in seq_len(nrow(rl))) {
    add("reliability", paste0(rl$metric[i], "_model_r"), rl$model_r[i], "r",
        description = "yearly anomalies, out-of-fold model vs image-pinned reconstruction")
    if (!is.null(rl$image_r)) add("reliability", paste0(rl$metric[i], "_image_r"), rl$image_r[i], "r",
        description = "the same against the images alone (middle of the melt or onset bracket)")
    add("reliability", paste0(rl$metric[i], "_reported"),
        if (!as.logical(rl$season_ok[i])) 0 else if (as.logical(rl$model_ok[i])) 2 else 1, "",
        description = paste0("2 all series, 1 reconstruction where images carry it (no hindcast), 0 left out: ", rl$reason[i]))
  }
  is_ <- a(file.path("diagnostics", "image_sensitivity.csv"))
  if (!is.null(is_)) {
    add("reliability", "scd_rel_err_model_alone", is_$scd_rel_err_smooth[is_$k == 0], "share",
        description = "image thinning: error of a year's snow days from the model alone / year-to-year SD (image_sensitivity())")
    add("reliability", "images_needed_scd", is_$images_needed_scd[1], "images",
        description = "image thinning: images a year needs for its snow days to be within 0.3 of the year-to-year SD (0: the model alone)")
  }
  st <- a(file.path("diagnostics", "sensor_trends.csv"))
  if (!is.null(st)) for (i in seq_len(nrow(st))) {
    v <- st$metric[i]; yy <- c(st$first[i], st$last[i])
    add("reliability", paste0(v, "_images_minus_model_trend"), st$difference[i], "day/decade", "recon", yy[1], yy[2],
        description = "trend of reconstruction minus out-of-fold model over the image years: a sensor effect or a change the weather does not explain")
    add("reliability", paste0(v, "_images_minus_model_trend_se"), st$difference_se[i], "day/decade", "recon", yy[1], yy[2])
    add("reliability", paste0(v, "_sensor_trend"), st$sensor_part[i], "day/decade", "recon", yy[1], yy[2],
        description = "trend that differences between the sensors' snow labels could add (sensor_effects())")
    add("reliability", paste0(v, "_sensor_trend_se"), st$sensor_part_se[i], "day/decade", "recon", yy[1], yy[2])
  }
  if (!is.null(ry)) add("reliability", "scd_years_kept_share", mean(as.logical(ry$scd_ok)), "share",
                        description = "image years with enough scenes for their snow days when the model is not reliable")

  if (!is.null(info$forest_mask)) {
    add("landscape", "forest_mask", match(info$forest_mask, c("forest", "treeline", "none")), "",
        description = paste0("1 forest, 2 treeline, 3 none (used: ", info$forest_mask, ")"))
    add("landscape", "water_mask", as.numeric(isTRUE(info$water_mask)), "", description = "1 water left out")
  }
  tl <- a("treeline.csv")
  if (!is.null(tl)) {
    add("landscape", "treeline_detected", as.numeric(tl$detected[1]), "", description = "1: a climatically controlled treeline was found (else no treeline numbers)")
    if (!is.null(tl$status))
      add("landscape", "treeline_status", match(tl$status[1], c("climatic treeline", "no climatic treeline", "no forest")), "",
          description = paste0("1 climatic treeline, 2 forest but no climatic treeline (patchy or diffuse), 3 no forest (", tl$status[1], ")"))
    if (isTRUE(as.logical(tl$detected[1]))) {
      add("landscape", "treeline_elevation", tl$z_mean[1], "m", description = "mean elevation of the masking line (aspect and position dependent)")
      add("landscape", "treeline_north_minus_south", tl$z_north[1] - tl$z_south[1], "m", description = "line on north- minus south-facing slopes")
    }
  }
  sca <- a("landscape_sca_daily.csv.gz")
  if (!is.null(sca)) {
    add("landscape", "analysed_area", info$n_valid * 900 / 1e6, "km2",
        description = "area of the snow-cover estimates (excluded land cover, glaciers and forest belt left out)")
    add("landscape_snow", "sca_daily_first_year", min(sca$hyear), "year", description = "landscape_sca_daily.csv.gz: daily snow-covered area with SE")
    add("landscape_snow", "sca_se_recon_mean", mean(sca$se[sca$source == "recon"]), "share", "recon", description = "mean daily SE (sampling)")
    if (any(sca$source == "model"))
      add("landscape_snow", "sca_se_model_mean", mean(sca$se[sca$source == "model"]), "share", "model", description = "mean daily SE (sampling and model error)")
  }

  # ---- pixel trends (design-weighted landscape means)
  fpt <- rfile(ls, "pixel_trends.csv")
  pt <- if (file.exists(fpt)) read_csv_any(fpt) else NULL
  if (!is.null(pt)) {
    wi <- w[match(pt$pix, px$pix)]
    # SE of a landscape mean trend: from the scatter of the yearly landscape means, not from the pixels' SEs, which
    # share the weather of the years
    ann <- lapply(c(combined = "combined", recon = "recon"), function(sr) tryCatch(read_annual(ls, sr), error = function(e) NULL))
    land_se <- function(v, sr, use) {
      an <- ann[[sr]]; if (is.null(an)) return(NA_real_)
      wp <- ifelse(use, wi, 0)[match(an$pix, pt$pix)]
      k <- is.finite(an[[v]]) & (v == "scd" | an[[v]] < 367) & is.finite(wp) & wp > 0
      if (!any(k)) return(NA_real_)
      y <- tapply(an[[v]][k] * wp[k], an$hyear[k], sum) / tapply(wp[k], an$hyear[k], sum)
      trend_dec(as.numeric(y), as.numeric(names(y)))[["se"]]
    }
    for (sr in c("combined", "recon")) for (v in c("sdd", "onset", "scd")) {
      mc <- paste0(v, "_", sr, "_mean"); tc <- paste0(v, "_", sr, "_trend"); uc <- paste0(v, "_", sr, "_usable")
      if (!all(c(mc, tc) %in% names(pt))) next
      use <- if (uc %in% names(pt)) as.logical(pt[[uc]]) %in% TRUE else rep(TRUE, nrow(pt))
      add("pixel_trends", paste0(v, "_mean"), stats::weighted.mean(pt[[mc]][use], wi[use], na.rm = TRUE), "day", sr,
          description = c(sdd = "melt-out day of the hydrological year", onset = "snow onset day of the hydrological year",
                          scd = "snow-covered days")[[v]])
      add("pixel_trends", paste0(v, "_trend"), stats::weighted.mean(pt[[tc]][use], wi[use], na.rm = TRUE), "day/decade", sr,
          description = "design-weighted mean of the pixel trends (pixels where the metric is usable)")
      add("pixel_trends", paste0(v, "_trend_se"), land_se(v, sr, use), "day/decade", sr,
          description = "standard error of the landscape mean trend (year-to-year scatter of the landscape means, AR(1))")
      tt <- pt[[tc]][use]
      add("pixel_trends", paste0(v, "_trend_p10"), stats::quantile(tt, 0.1, na.rm = TRUE), "day/decade", sr,
          description = "10th percentile of the pixel trends (within-landscape spread)")
      add("pixel_trends", paste0(v, "_trend_p90"), stats::quantile(tt, 0.9, na.rm = TRUE), "day/decade", sr)
      if (v == "sdd") {
        add("pixel_trends", "timing_trend_share", stats::weighted.mean(use, wi, na.rm = TRUE), "share", sr,
            description = "share of the landscape with melt-out trends (snow every year, melting in at least 80 % of the years)")
        ac <- paste0("absent_", sr, "_share")
        if (ac %in% names(pt)) add("pixel_trends", "no_snow_some_years_share", stats::weighted.mean(pt[[ac]] > 0, wi, na.rm = TRUE),
                                   "share", sr, description = "share of the landscape without a lasting snow season in some years")
      }
      sc <- paste0(v, "_", sr, "_sen")
      if (sc %in% names(pt)) {
        add("pixel_trends", paste0(v, "_sen"), stats::weighted.mean(pt[[sc]][use], wi[use], na.rm = TRUE), "day/decade", sr,
            description = "design-weighted mean of the pixel Theil-Sen slopes")
        zc <- paste0(v, "_", sr, "_mk_z")
        add("pixel_trends", paste0(v, "_mk_share_neg"), stats::weighted.mean(pt[[zc]][use] < -1.96, wi[use], na.rm = TRUE),
            "share", sr, description = "share of pixels with a significant decrease (Mann-Kendall z < -1.96)")
        add("pixel_trends", paste0(v, "_mk_share_pos"), stats::weighted.mean(pt[[zc]][use] > 1.96, wi[use], na.rm = TRUE),
            "share", sr, description = "share of pixels with a significant increase (Mann-Kendall z > 1.96)")
      }
    }
  }

  # ---- landscape snow cover
  lt <- a("landscape_trends.csv")
  if (!is.null(lt)) for (i in seq_len(nrow(lt))) if (lt$series[i] %in% c("combined", "recon") &&
                                                     !grepl("^cover_", lt$metric[i]) || lt$series[i] == "combined") {
    add("landscape_snow", paste0(lt$metric[i], "_mean"), lt$mean[i], lt$unit[i], lt$series[i], lt$first[i], lt$last[i])
    add("landscape_snow", paste0(lt$metric[i], "_trend"), lt$trend_per_decade[i], paste0(lt$unit[i], "/decade"),
        lt$series[i], lt$first[i], lt$last[i])
    add("landscape_snow", paste0(lt$metric[i], "_trend_se"), lt$se[i], paste0(lt$unit[i], "/decade"),
        lt$series[i], lt$first[i], lt$last[i])
    if (!is.null(lt$sen_per_decade) && !grepl("^cover_", lt$metric[i]))
      add("landscape_snow", paste0(lt$metric[i], "_sen"), lt$sen_per_decade[i], paste0(lt$unit[i], "/decade"),
          lt$series[i], lt$first[i], lt$last[i], description = "Theil-Sen slope")
  }

  # ---- climate controls
  cc <- a("climate_controls_summary.csv")
  if (!is.null(cc)) for (v in setdiff(names(cc), c("series", "first", "last", "n_pixels")))
    add("climate_controls", v, cc[[v]],
        if (grepl("share|r2", v)) "share" else if (grepl("^contrib_|^sdd_trend$|^explained_trend$", v)) "day/decade" else
          c(trend_acc_snowfall = "mm/decade", trend_acc_temperature = "degC/decade",
            trend_melt_warmth = "degree day/decade", trend_melt_radiation = "W m-2/decade")[v] |> unname() |> (\(u) if (is.na(u)) "" else u)(),
        cc$series, cc$first, cc$last)
  ci <- a("climate_controls_summary_images.csv")
  if (!is.null(ci)) for (v in intersect(c("r2", "r2_adj", "winter_share", "temperature_share"), names(ci)))
    add("climate_controls", paste0(v, "_images"), ci[[v]], "share", "images", ci$first, ci$last,
        description = "the same from melt-out dates of the images alone (no part of the model in them)")
  ccr <- a("climate_controls_relations.csv")
  if (!is.null(ccr)) for (resp in c("winter_share", "temperature_share")) {
    r <- ccr[ccr$response == resp, ]
    for (pr in c("elevation", "mean_scd")) if (pr %in% r$predictor)
      add("climate_controls", paste0(resp, "_vs_", pr), r$coef_per_sd[r$predictor == pr], "share per SD", cc$series %||% "",
          description = "partial relation across pixels (standardised predictor)")
  }

  # ---- snow continuity
  for (sr in c("recon", "model")) {
    co <- a(sprintf("continuity_summary_%s.csv", sr))
    if (is.null(co)) next
    unit <- c(cont = "share", thaws = "per season", thaw_days = "day", out_share = "share", no_season = "share",
              class = "", share_continuous = "share", share_intermittent = "share", share_ephemeral = "share",
              cont_trend = "share/decade", cont_trend_se = "share/decade", cont_sen = "share/decade", cont_mk_z = "z",
              thaws_trend = "thaws per season/decade", thaws_sen = "thaws per season/decade")
    desc <- c(cont = "snow-covered share of the snow season (design-weighted mean)",
              class = "landscape class: 1 continuous, 2 intermittent, 3 ephemeral",
              thaws = "snow-free spells inside the season", out_share = "share of snow days outside the snow season",
              no_season = "share of pixel-years without a lasting snow season")
    co$class <- match(co$class, c("continuous", "intermittent", "ephemeral"))
    for (v in intersect(names(unit), names(co)))
      add("continuity", v, co[[v]], unit[[v]], sr, co$first, co$last,
          description = if (v %in% names(desc)) desc[[v]] else "")
  }

  # ---- thermal exposure
  for (sr in c("recon", "model")) {
    ex <- a(sprintf("exposure_summary_%s.csv", sr))
    if (is.null(ex)) next
    for (v in setdiff(names(ex), c("series", "first", "last", "n_years")))
      add("thermal_exposure", v, ex[[v]],
          if (v == "snow_part_per_free_day") "degree day per day" else
            paste0(if (grepl("sw", v)) "MJ m-2" else if (grepl("days", v)) "day" else "degree day",
                   if (grepl("^trend_|_climate$|_snow$|_interaction$", v)) "/decade" else ""),
          sr, ex$first, ex$last)
  }

  # ---- snow-season wind and its change
  ws <- a(file.path("wind", "wind_summary.csv")); wc <- a(file.path("wind", "wind_change.csv"))
  wt <- a(file.path("wind", "wind_trends.csv"))
  if (!is.null(ws)) {
    iy <- as.integer(strsplit(ws$image_years, "-")[[1]])
    add("wind", "drift_from", ws$prevailing_drift_from, "deg", first = iy[1], last = iy[2],
        description = "direction the drifting snow-season wind comes from (resultant drift, image years)")
    add("wind", "drift_steadiness", ws$steadiness, "share", first = iy[1], last = iy[2], description = "1 = all drift from one direction")
    add("wind", "changed", as.numeric(ws$changed), "flag", description = if (ws$changed) ws$reason else
        "no clear change of the snow-season wind: hindcasts not flagged")
  }
  if (!is.null(wc)) for (i in seq_len(nrow(wc))) {
    yb <- as.integer(strsplit(wc$years_before[i], "-")[[1]])
    add("wind", wc$quantity[i], wc$change[i], c("deg", "m/s", "ratio")[i], first = yb[1],
        last = as.integer(strsplit(wc$years_images[i], "-")[[1]])[2],
        description = sprintf("image years vs years before the images (95 %% interval %.2f..%.2f)", wc$lo[i], wc$hi[i]))
  }
  if (!is.null(wt)) for (v in intersect(c("mean_speed", "dp"), wt$quantity)) {
    r <- wt[wt$quantity == v, ]; yy <- as.integer(strsplit(r$years, "-")[[1]])
    add("wind", paste0(v, "_trend_rel"), r$relative_trend, "share/decade", first = yy[1], last = yy[2],
        description = sprintf("relative trend (z %.1f)", r$z))
  }

  # ---- which terrain factors explain the snow and its change
  for (rt in c("typical", "trend", "sen", "variability")) {
    df <- a(file.path("drivers", paste0("snow_drivers_", rt, "_fit.csv")))
    di <- a(file.path("drivers", paste0("snow_drivers_", rt, "_importance.csv")))
    if (is.null(df)) next
    for (i in seq_len(nrow(df))) {
      r <- df[i, ]; k <- paste0(r$response, "_", rt)
      add("snow_drivers", paste0(k, "_cv_r2"), r$cv_r2, "share", series = r$series, first = r$period_start,
          last = r$period_end, description = "block cross-validated R2 of the terrain model")
      if (!is.null(di)) {
        im <- di[di$response == r$response & di$term != "location", ]
        if (nrow(im)) {
          j <- which.max(im$unique_dev)
          add("snow_drivers", paste0(k, "_top_unique_dev"), im$unique_dev[j], "share", series = r$series,
              first = r$period_start, last = r$period_end, description = paste0(im$term[j], if (!is.null(im$shape)) paste0(" (", im$shape[j], ")") else ""))
        }
      }
    }
  }

  kn <- do.call(rbind, kn)
  kn <- cbind(site = ls$site_name, kn)
  utils::write.csv(kn, file.path(d, "key_numbers.csv"), row.names = FALSE)

  # ---- one table of the pixels
  tab <- px[, intersect(c("pix", "type", "point_id", "x", "y", "elev", "slope", "northness", "eastness", "rad_may",
                          "tpi_s", "tpi_l", "scd", "esalc", "stratum", "cluster", "design_w"), names(px))]
  names(tab)[names(tab) == "scd"] <- "scd_snowman"
  if ("slope" %in% names(tab)) tab$slope <- tab$slope * 180 / pi         # degrees, as in the analysis tables
  join <- function(tab, x, prefix, drop = c("weight", "cluster", "elevation")) {
    if (is.null(x)) return(tab)
    x <- x[, setdiff(names(x), drop), drop = FALSE]
    names(x)[names(x) != "pix"] <- paste0(prefix, names(x)[names(x) != "pix"])
    merge(tab, x, by = "pix", all.x = TRUE)
  }
  if (!is.null(pt)) tab <- join(tab, pt, "", drop = c("x", "y", "elev", "design_w"))
  tab <- join(tab, a("climate_controls_pixels.csv"), "cc_", drop = c("weight", "cluster", "elevation", "mean_scd"))
  tab <- join(tab, a("exposure_pixels_recon.csv"), "exp_recon_")
  tab <- join(tab, a("exposure_pixels_model.csv"), "exp_model_")
  dp <- a(file.path("drivers", "snow_drivers_pixels.csv"))
  if (!is.null(dp)) tab <- join(tab, dp[, intersect(c("pix", "wind_shelter", "sky_view", "log_dist_sea",
                                                       grep("^variability_", names(dp), value = TRUE)), names(dp))], "")
  tab <- join(tab, a("continuity_pixels_recon.csv"), "cont_", drop = c("x", "y", "elev", "weight", "design_w"))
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
  ex <- function(...) file.exists(lpath(ls, "results", ...))
  maps <- if (ex("maps")) list.files(lpath(ls, "results", "maps"), pattern = "\\.tif$") else character(0)
  lines <- c(
    sprintf("# kinos outputs: %s", ls$site_name), "",
    sprintf("Written %s by kinos %s. Days are days of the hydrological year (day 1 = 1 %s) unless said otherwise.",
            format(Sys.time(), "%Y-%m-%d"), as.character(utils::packageVersion("kinos")), month.name[season_of(ls)$start]),
    "Series: `recon` image-anchored reconstruction (Landsat years); `model` the daily model alone (every year with weather, consistent through time); `combined` the reconstruction extended back with the model, shifted by their mean difference.", "",
    "Full description of every file and variable: https://github.com/poniitty/kinos/blob/main/OUTPUTS.md", "",
    "## summary/ (start here)", "",
    "| File | Content |", "|---|---|",
    "| `diagnostics/reliability.csv` | what is reported and why: per metric the model's skill against the images and the decision (`assess_reliability()`) |",
    "| `key_numbers.csv` | the main numbers, one per row (section, metric, value, unit, series, first and last year, description); the same rows for every landscape: stack them with `collect_summaries()` |",
    "| `pixels.csv.gz` | one row per sampled 30 m pixel: position (`x`, `y`, CRS of the landscape), terrain, mean snow, trends and the analyses (`cc_` climate controls, `exp_recon_`/`exp_model_` thermal exposure, `wind_shelter`, `sky_view`, `log_dist_sea` and `variability_<metric>` of the driver analysis, `cont_` snow continuity: `cont_class`, `cont_thaw_flag`; `trend_flag_<series>` says where melt-out and onset trends are comparable); `design_w` weights the random pixels to the analysed area |",
    "| `landscape_annual.csv` | snow cover of the whole landscape per year |",
    "| `README.md` | this file |", "",
    "## results/", "",
    "| File | Content |", "|---|---|",
    "| `landscape_sca_daily.csv.gz` | daily snow-covered area of the whole period: share (`sca`) and km2 of the analysed area, SE (sampling; before the images also model error), `source`, and the `recon` and `model` series as they are |",
    "| `landscape_annual.csv`, `landscape_monthly.csv`, `landscape_trends.csv` | per year: landscape snow days, days the cover falls below 90/50/10 % (`melt90`, `melt50`, `melt10`), `onset50`, end-of-summer cover; monthly cover; trends per decade (least squares with AR(1)-adjusted SE, and Theil-Sen with 95 % interval and Mann-Kendall z) |",
    "| `annual_recon.csv.gz`, `annual_model.csv.gz` | melt-out (`sdd`), onset and snow days (`scd`) per pixel and year (`read_annual()`; 367 = snow survived the summer) |",
    "| `pixel_trends.csv` | trends per pixel and series (least squares and Theil-Sen), persistence class |",
    "| `climate_controls_*.csv` | melt-out against accumulation snowfall and temperature, melt-period warmth and radiation: per pixel (`b_` days per SD, `u_` per unit, `share_` Shapley shares of R2, `winter_share`, `temperature_share`, `contrib_` trend contributions), across pixels (`_relations`), by quintiles (`_bins`), landscape means (`_summary`) |",
    "| `exposure_*_<series>.csv(.gz)` | degree days and radiation of the snow-free period per pixel and year; trend split into climate, snow and interaction parts |",
    "| `wind/` | snow-season wind per year, drift rose, change between the hindcast-only and the image years (`wind_change.csv`, `wind_summary.csv`: is the hindcast flagged?) |",
    "| `drivers/snow_drivers_<response>_*.csv`, `drivers/figures/` | which terrain factors explain typical snow, its trends and variability (GAMs of the sampled pixels): fit, importance, shapes, screening |",
    "| `drivers/` | model-based sensitivity, trend attribution and annual drivers (if run) |",
    if (ex("treeline.csv")) "| `treeline.csv`, `tundra.gpkg`, `tundra.tif` | the elevational treeline (parameters, line by aspect, checks) and the tundra above it, the area analysed |" else NULL,
    "| `maps/` | 30 m maps (below) |",
    "| `diagnostics/` | model skill (`model_cv.csv`, `model_skill.csv`, `skill_melt_timing.csv`), reconstruction tuning, removed scenes, sensor effects, season detection, per-fold model spread |", "",
    "## results/maps/", "",
    if (length(maps)) paste0("* `", maps, "`") else "* (not made)",
    "", "`<metric>_annual.tif`: one layer per hydrological year (`sdd`, `onset`, `scd`); `trends_<first>_<last>.tif`: trends (days per decade) and persistence class; `snow_summary.tif` (from `map_summary()`): decadal and normal-period means, trends of several periods, year-to-year variability and climate controls in one file, its layers described in `snow_summary_layers.csv`.", "",
    "## Working files (removable with `clean_kinos(ls, \"work\")`)", "",
    "`features.rds`, `curves/` (rebuilt by the steps), `daily/` (daily snow probability per pixel, `read_daily_snow()`), `model/` (fitted models and their weather kit: needed for projections and for rerunning the analyses), `obs.rds`, `scenes.rds`. Kept: `results/`, `summary/`, `weather/` (ERA5-Land daily weather incl. dewpoint and VPD), `pixels.rds`, `geolocation.csv`, `kinos.rds`.", "",
    "## Units", "",
    "Days; trends per decade. Snow-covered area as a share of the analysed area (land without the excluded land cover, glaciers and, with the treeline mask, the forest belt). Degree days above 0 degC; shortwave radiation at the surface, terrain-corrected (beam on the slope, no cast shadows); temperature downscaled with a constant lapse rate (no inversions). VPD in kPa.")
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
