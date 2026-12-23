#' One GeoTIFF of the key snow maps of a landscape
#'
#' Summarises the annual 30 m maps of [map_snow()] into a single multi-layer GeoTIFF,
#' `results/maps/snow_summary.tif`, with a table of its layers (`snow_summary_layers.csv`: name, what
#' it is, unit, years). Layers (days are days of the hydrological year; trends in days per decade):
#'
#' * `analysed`: 1 where the landscape is mapped (the masks of [sample_pixels()]).
#' * `<metric>_mean_<decade>`: mean snow-cover duration (`scd`), melt-out (`sdd`) and onset per decade
#'   (hydrological years 1950-1959 = `1950s`; decades with at least `min_decade_years` mapped years). In
#'   years when the snow survived the summer, melt-out is 367.
#' * `<metric>_mean_<first>_<last>`: means over `normal` (default the WMO normal 1991-2020) and, if
#'   given, over the hydrological `years` of your choice (`<metric>_mean_selected`).
#' * `<metric>_change_<last decade>`: the mean of the last full decade minus the normal.
#' * `persistence`, `survive_share`: snow persistence class (1 seasonal, 2 occasional, 3 frequent,
#'   4 perennial) and the share of years with snow surviving the summer, over the longest trend period.
#' * `absent_share`: the share of years without a lasting snow season, over the longest trend period.
#' * `trend_mask`: where melt-out and onset trends are comparable, over the longest trend period: 0
#'   comparable (a snow season and a melt-out every year), 1 no lasting snow season in some years (more
#'   than `trends$max_absent`), 2 snow survived the summer in up to 20 % of the years (censored melt-out
#'   trend), 3 snow survived more often. Each melt-out and onset trend layer is left out where its own period has
#'   code 1
#'   or 3 (they would rest on the snowy, or melting, years alone); means, changes and variability are
#'   kept everywhere (in cells of code 1 the annual maps give a melt-out and onset also in the years
#'   without a lasting season, so read those with care). Snow-day layers, trends included, are kept
#'   everywhere: a snowless year counts as no snow days. Use `trend_mask > 0` to leave such cells out.
#' * `<metric>_trend_<first>_<last>`: trends per cell for each period in `periods` (default 1951, 1984
#'   and 2000 to the last mapped year) and `period`, given only where the persistence class allows it
#'   (see [map_trends()]), least squares, and with `sen` the Theil-Sen slopes
#'   `<metric>_sen_<first>_<last>` (median of the pairwise slopes between years: robust to single
#'   unusual years).
#' * `sdd_iav_<first>_<last>`, `scd_iav_...`: year-to-year variability, the standard deviation of the
#'   detrended series over `iav_period` (default 2000 onwards: the densest images); melt-out only for
#'   cells where the snow melted every year.
#' * `ctrl_*`: the climate controls of melt-out per cell, over `controls_period` (default the image
#'   years from 1984): as in [climate_controls()], the mapped melt-out is regressed on accumulation
#'   snowfall and temperature and on the melt-period warmth and radiation at the cell's elevation, in
#'   windows set by the cell's mean melt-out. `ctrl_r2` is the explained share of the year-to-year
#'   variance. `ctrl_winter_share` and `ctrl_temperature_share` are the parts of it due to the
#'   accumulation period (vs the melt period) and to temperature (vs snowfall and radiation).
#'   `ctrl_temp_vs_precip` is temperature / (temperature + snowfall): above 0.5 the melt-out follows
#'   temperature more than snowfall. Only cells where the snow melted in every year of the period.
#'   These layers need the fitted model (`model/`); after `clean_kinos(ls, "models")` they are left out.
#' * `continuity`, `continuity_thaws`, `continuity_outside`, `continuity_class`: how continuous the snow
#'   cover is in the snow season, from [snow_continuity()] (image years), when it has been run with
#'   `map = TRUE`; `thaw_flag` 1 where the season has on average `max_thaws` (1) or more thaws. Where the class is 2 (intermittent) or 3 (ephemeral), the snow comes and goes over
#'   the winter and the melt-out and onset layers are weak measures: use the snow-day layers.
#'
#' @param ls A landscape after [map_snow()] (annual maps, `method = "per_year"` or `"lowrank"`).
#' @param periods List of `c(first, last)` hydrological years for trends; `NA` as last = the last mapped
#'   year. Periods shorter than 10 mapped years are left out.
#' @param period An additional period of your own, `c(first, last)`.
#' @param years Optional hydrological years whose means are added as `<metric>_mean_selected`.
#' @param normal `c(first, last)` of the reference means (and of the change of the last decade).
#' @param iav_period,controls_period `c(first, last)`; `NA` as last = the last mapped year.
#' @param min_decade_years Mapped years a decade needs for its means.
#' @param melt_days Length of the melt window of the climate controls.
#' @param sen Also the Theil-Sen trend layers (about 2 minutes per metric for 450 000 cells and 76
#'   years).
#' @param chunk Approximate number of cells handled at a time.
#' @return The file name, invisibly.
#' @export
map_summary <- function(ls, periods = list(c(1951, NA), c(1984, NA), c(2000, NA)), period = NULL, years = NULL,
                        normal = c(1991, 2020), iav_period = c(2000, NA), controls_period = c(1984, NA),
                        min_decade_years = 5, melt_days = 60, sen = TRUE, chunk = 50000L) {
  check_landscape(ls)
  if (!model_reliable(ls)) {
    msg("%s: no summary map: it needs melt-out, onset and snow days and the model's weather response, and some are left out here (results/diagnostics/reliability.csv); the yearly maps are in results/maps/", ls$site_name)
    return(invisible(NULL))
  }
  f <- function(v) rfile(ls, "maps", paste0(v, "_annual.tif"))
  if (!all(file.exists(f(c("sdd", "onset", "scd"))))) stop("run map_snow() first")
  mets <- c("scd", "sdd", "onset")
  R <- lapply(stats::setNames(mets, mets), function(v) terra::rast(f(v)))
  yrs <- as.integer(names(R$sdd)); last <- max(yrs)
  fix <- function(p) { p <- as.numeric(p); if (is.na(p[2])) p[2] <- last; p }
  layers <- list(); info <- list()
  add <- function(r, name, what, unit, first = NA, lst = NA) {
    names(r) <- name; layers[[name]] <<- r
    info[[name]] <<- data.frame(layer = name, description = what, unit = unit, first = first, last = lst)
  }
  t0 <- Sys.time()
  add(terra::ifel(is.na(R$scd[[1]]), NA, 1), "analysed", "1 where the landscape is mapped", "")
  mean_of <- function(v, sel) terra::app(R[[v]][[which(yrs %in% sel)]], mean, na.rm = TRUE)
  lab <- c(scd = "snow-covered days", sdd = "melt-out day (367: snow survived)", onset = "snow onset day")
  # ---- decades, normal, selected years, recent change
  dec <- yrs %/% 10 * 10
  for (d in sort(unique(dec))) {
    sel <- yrs[dec == d]
    if (length(sel) < min_decade_years) next
    for (v in mets) add(mean_of(v, sel), sprintf("%s_mean_%ds", v, d), paste("mean", lab[[v]], "of the decade"), "day", min(sel), max(sel))
  }
  nrm <- intersect(seq(normal[1], normal[2]), yrs)
  if (length(nrm) >= 10) {
    for (v in mets) add(mean_of(v, nrm), sprintf("%s_mean_%d_%d", v, normal[1], normal[2]), paste("mean", lab[[v]]), "day",
                        min(nrm), max(nrm))
    full_dec <- sort(unique(dec[ave(yrs, dec, FUN = length) == 10]))
    if (length(full_dec)) {
      ld <- max(full_dec); sel <- yrs[dec == ld]
      for (v in mets) add(mean_of(v, sel) - layers[[sprintf("%s_mean_%d_%d", v, normal[1], normal[2])]],
                          sprintf("%s_change_%ds", v, ld), sprintf("mean of the %ds minus the %d-%d mean (%s)", ld, normal[1], normal[2], lab[[v]]),
                          "day", min(sel), max(sel))
    }
  }
  if (!is.null(years)) {
    sel <- intersect(years, yrs)
    if (!length(sel)) warning("None of `years` is mapped", call. = FALSE) else
      for (v in mets) add(mean_of(v, sel), sprintf("%s_mean_selected", v), paste("mean", lab[[v]], "of the selected years:",
                                                                                paste(sel, collapse = " ")), "day", min(sel), max(sel))
  }
  # ---- trends
  per <- lapply(c(periods, if (!is.null(period)) list(period)), fix)
  per <- per[!duplicated(vapply(per, paste, "", collapse = "-"))]
  per <- per[vapply(per, function(p) sum(yrs >= p[1] & yrs <= p[2]) >= 10, logical(1))]
  per <- lapply(per, function(p) c(max(p[1], min(yrs)), min(p[2], last)))
  longest <- per[[which.max(vapply(per, diff, 0))]]
  for (p in per) {
    tr <- trend_raster(ls, p, chunk, sen)
    if (identical(p, longest)) {
      add(tr$persistence, "persistence", "snow persistence class: 1 seasonal, 2 occasional, 3 frequent, 4 perennial", "class", p[1], p[2])
      add(tr$survive_share, "survive_share", "share of years with snow surviving the summer", "share", p[1], p[2])
      add(tr$absent_share, "absent_share", "share of years without a lasting snow season", "share", p[1], p[2])
      add(trend_flag(tr$persistence, tr$absent_share, ls$settings$trends$max_absent %||% 0), "trend_mask",
          "melt-out and onset trends: 0 comparable (snow and melt every year), 1 no lasting snow in some years (no timing trends), 2 snow survived the summer in up to 20 % of the years (censored melt-out trend), 3 snow survived more often (no timing trends)",
          "class", p[1], p[2])
    }
    for (v in mets) add(tr[[paste0(v, "_trend")]], sprintf("%s_trend_%d_%d", v, p[1], p[2]), paste("trend of the", lab[[v]]),
                        "day per decade", p[1], p[2])
    if (sen) for (v in mets) add(tr[[paste0(v, "_sen")]], sprintf("%s_sen_%d_%d", v, p[1], p[2]),
                                 paste("Theil-Sen trend of the", lab[[v]]), "day per decade", p[1], p[2])
  }
  # ---- year-to-year variability and climate controls, cell blocks
  ip <- fix(iav_period); cp <- fix(controls_period)
  iy <- which(yrs >= ip[1] & yrs <= ip[2]); cy <- which(yrs >= cp[1] & yrs <= cp[2])
  if (!file.exists(lpath(ls, "model", "kit.rds"))) {
    msg("%s: no fitted model (model/ removed by clean_kinos()?): climate-control layers left out", ls$site_name)
    cy <- integer(0)
  }
  ext <- cell_blocks(ls, R, yrs, iy, cy, melt_days, chunk)
  tmpl <- R$scd[[1]]
  mk <- function(v) terra::rast(tmpl, vals = v)
  if (length(iy) >= 8) {
    add(mk(ext$sdd_iav), sprintf("sdd_iav_%d_%d", ip[1], ip[2]), "SD of the detrended melt-out (cells where the snow melted every year)", "day", yrs[min(iy)], yrs[max(iy)])
    add(mk(ext$scd_iav), sprintf("scd_iav_%d_%d", ip[1], ip[2]), "SD of the detrended snow-covered days", "day", yrs[min(iy)], yrs[max(iy)])
  }
  if (length(cy) >= 12) {
    cf <- yrs[min(cy)]; cl <- yrs[max(cy)]
    add(mk(ext$r2), "ctrl_r2", "share of the year-to-year melt-out variance explained by the four weather variables", "share", cf, cl)
    add(mk(ext$winter), "ctrl_winter_share", "part of the explained variance due to the accumulation period (snowfall, temperature)", "share", cf, cl)
    add(mk(ext$temp), "ctrl_temperature_share", "part of the explained variance due to temperature (accumulation temperature, melt-period warmth)", "share", cf, cl)
    add(mk(ext$prec), "ctrl_precipitation_share", "part of the explained variance due to accumulation snowfall", "share", cf, cl)
    add(mk(ext$temp / (ext$temp + ext$prec)), "ctrl_temp_vs_precip", "temperature / (temperature + snowfall) share: above 0.5 more responsive to temperature", "index", cf, cl)
  }
  # ---- snow continuity (snow_continuity(), mapped from the pixels)
  fc <- rfile(ls, "maps", "continuity_recon.tif")
  if (file.exists(fc)) {
    cr <- terra::rast(fc)
    co <- tryCatch(utils::read.csv(rfile(ls, "continuity_summary_recon.csv")), error = function(e) NULL)
    cf <- co$first %||% NA; cl <- co$last %||% NA
    add(cr$cont, "continuity", "snow-covered share of the snow season (onset to melt-out), mean over the years", "share", cf, cl)
    add(cr$thaws, "continuity_thaws", "snow-free spells of at least 3 days inside the snow season, per season", "count", cf, cl)
    add(cr$out_share, "continuity_outside", "share of the snow days outside the snow season", "share", cf, cl)
    add(cr$class, "continuity_class", "snow continuity: 1 continuous, 2 intermittent, 3 ephemeral (melt-out dates weak where > 1)", "class", cf, cl)
    mt <- continuity_settings(ls)$max_thaws
    add(terra::ifel(is.na(cr$thaws), NA, cr$thaws >= mt), "thaw_flag",
        sprintf("1 where the snow season has on average %g or more thaws (snow-free spells of at least %g days)", mt,
                continuity_settings(ls)$thaw_days), "flag", cf, cl)
  }
  out <- terra::rast(layers)
  fo <- rpath(ls, "maps", "snow_summary.tif")
  write_atomic(out, fo, function(x, ff) terra::writeRaster(x, ff, datatype = "FLT4S", overwrite = TRUE, filetype = "GTiff",
                                                           gdal = c("COMPRESS=DEFLATE", "PREDICTOR=3")))
  tab <- do.call(rbind, info); rownames(tab) <- NULL
  utils::write.csv(tab, rpath(ls, "maps", "snow_summary_layers.csv"), row.names = FALSE)
  msg("%s: snow summary map with %d layers (%.1f min): %s", ls$site_name, terra::nlyr(out),
      as.numeric(difftime(Sys.time(), t0, units = "mins")), fo)
  invisible(fo)
}

# Per cell, in blocks of rows: the detrended SD of melt-out and snow days over the years iy, and the
# Shapley shares of the climate controls of melt-out over the years cy. Cells share the weather of
# their elevation band and the windows of their mean melt-out (5-day classes), so each group is solved
# at once.
cell_blocks <- function(ls, R, yrs, iy, cy, melt_days, chunk) {
  start <- NA
  if (length(cy) >= 12) {
    kit <- readRDS(lpath(ls, "model", "kit.rds"))
    W <- make_weather(kit$weather_daily, kit$bands, kit$z_ref, kit$lat, kit$weather_settings)
    SW <- kit$weather_daily$SW
    start <- match(hydro_start(yrs[cy], kit$hydro_start_month), W$dates)
    zb <- kit$bands; bm <- if (length(zb) > 1) diff(zb[1:2]) else 25
  }
  elev <- terra::rast(ls$snow_vars)$elevation
  if (!terra::compareGeom(elev, R$sdd, stopOnError = FALSE)) elev <- terra::resample(elev, R$sdd)
  nc <- terra::ncell(R$sdd); ncl <- terra::ncol(R$sdd); nrw <- terra::nrow(R$sdd)
  out <- list(sdd_iav = rep(NA_real_, nc), scd_iav = rep(NA_real_, nc), r2 = rep(NA_real_, nc),
              winter = rep(NA_real_, nc), temp = rep(NA_real_, nc), prec = rep(NA_real_, nc))
  detr_sd <- function(Y, t) {             # columns of Y without NA
    tc <- t - mean(t); Yc <- sweep(Y, 2, colMeans(Y))
    b <- colSums(tc * Yc) / sum(tc^2)
    apply(Yc - outer(tc, b), 2, stats::sd)
  }
  subsets <- as.matrix(expand.grid(rep(list(c(FALSE, TRUE)), 4)))
  rows_per <- max(1L, floor(chunk / ncl))
  for (r0 in seq(1L, nrw, by = rows_per)) {
    nr <- min(rows_per, nrw - r0 + 1L)
    b <- (r0 - 1L) * ncl + seq_len(nr * ncl)
    rd <- function(v) t(terra::values(R[[v]], row = r0, nrows = nr, mat = TRUE))
    S <- rd("sdd"); C <- rd("scd")
    z <- terra::values(elev, row = r0, nrows = nr, mat = FALSE)
    # variability
    if (length(iy) >= 8) {
      Si <- S[iy, , drop = FALSE]; ok <- colSums(is.na(Si)) == 0 & colSums(Si >= 366) == 0
      if (any(ok)) out$sdd_iav[b[ok]] <- detr_sd(Si[, ok, drop = FALSE], yrs[iy])
      Ci <- C[iy, , drop = FALSE]; ok <- colSums(is.na(Ci)) == 0
      if (any(ok)) out$scd_iav[b[ok]] <- detr_sd(Ci[, ok, drop = FALSE], yrs[iy])
    }
    # climate controls
    if (length(cy) >= 12 && !anyNA(start)) {
      Sc <- S[cy, , drop = FALSE]
      ok <- colSums(is.na(Sc)) == 0 & colSums(Sc >= 366) == 0 & is.finite(z)
      if (!any(ok)) next
      m <- round(colMeans(Sc[, ok, drop = FALSE]) / 5) * 5
      band <- pmin(pmax(as.integer(floor((z[ok] - (zb[1] - bm / 2)) / bm) + 1L), 1L), length(zb))
      idx <- which(ok)
      grp <- split(seq_along(idx), paste(band, m))
      for (g in grp) {
        bb <- band[g[1]]; mm <- m[g[1]]
        if (mm <= melt_days + 10 || any(start + mm - 1 > length(W$dates))) next
        X <- t(vapply(seq_along(cy), function(k) {
          a <- start[k]:(start[k] + mm - melt_days - 1); mw <- (start[k] + mm - melt_days):(start[k] + mm - 1)
          c(sum(W$raw$snowf[a, bb]), mean(W$raw$T[a, bb]), sum(W$raw$pdd[mw, bb]), mean(SW[mw]))
        }, numeric(4)))
        use <- apply(X, 2, stats::sd) > 1e-9
        Y <- Sc[, idx[g], drop = FALSE]; Yc <- sweep(Y, 2, colMeans(Y)); tss <- colSums(Yc^2)
        r2s <- matrix(0, 16, length(g))
        for (k in 2:16) {
          sk <- subsets[k, ] & use
          if (!any(sk)) { r2s[k, ] <- 0; next }
          Q <- qr.Q(qr(scale(X[, sk, drop = FALSE], scale = FALSE)))
          r2s[k, ] <- colSums((crossprod(Q, Yc))^2) / pmax(tss, 1e-9)
        }
        key <- as.vector(subsets %*% 2^(0:3))
        R2 <- matrix(0, 16, length(g)); R2[key + 1, ] <- r2s
        sh <- matrix(0, 4, length(g))
        for (j in 1:4) for (k in 0:15) {
          if (bitwAnd(k, 2^(j - 1)) != 0) next
          s <- sum(bitwAnd(k, 2^(0:3)) != 0)
          sh[j, ] <- sh[j, ] + factorial(s) * factorial(3 - s) / 24 * (R2[k + 2^(j - 1) + 1, ] - R2[k + 1, ])
        }
        tot <- pmax(R2[16, ], 1e-9); cells <- b[idx[g]]
        out$r2[cells] <- R2[16, ]
        out$winter[cells] <- (sh[1, ] + sh[2, ]) / tot
        out$temp[cells] <- (sh[2, ] + sh[3, ]) / tot
        out$prec[cells] <- sh[1, ] / tot
      }
    }
  }
  out
}

# trend comparability code per cell or pixel: 0 comparable, 1 no lasting snow in some years, 2 occasional
# summer survival (censored melt-out trend), 3 frequent or perennial snow (works on numbers and SpatRasters)
trend_flag <- function(persistence, absent, max_absent = 0) {
  if (inherits(persistence, "SpatRaster")) {
    f <- terra::ifel(persistence >= 3, 3, terra::ifel(absent > max_absent, 1, terra::ifel(persistence == 2, 2, 0)))
    return(terra::ifel(is.na(persistence), NA, f))
  }
  p <- as.integer(persistence)
  ifelse(is.na(p), NA_integer_, ifelse(p >= 3, 3L, ifelse(absent > max_absent, 1L, ifelse(p == 2, 2L, 0L))))
}
