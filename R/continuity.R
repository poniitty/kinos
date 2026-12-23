#' How continuous the snow cover is during the snow season
#'
#' Where snow comes and goes over the winter (maritime or low-elevation landscapes), the melt-out day
#' is set by the last spring snowfall and is a weak measure of the snow season; snow days are then the
#' more robust measure. This function says, per pixel and for the landscape, how continuous the snow
#' cover is.
#'
#' Per pixel and hydrological year, from the stored daily snow probabilities: the snow season of
#' [read_annual()] (onset to melt-out, between the snow-free periods that bracket it, so that winter
#' thaws lie inside it) and within it
#' * `cont`: the expected snow-covered share of the season (mean daily probability);
#' * `thaws`: the number of snow-free spells (probability below 0.5) of at least `thaw_days` days;
#' * `thaw_days`: the snow-free days inside the season;
#' * `out_share`: the share of the year's snow days that lie outside the season (early or late
#'   snowfalls that melted away);
#' * a year in which no lasting snow season forms counts as `no_season`.
#'
#' Per pixel the means over the years, a `thaw_flag` (1 where the season has on average `max_thaws` or
#' more thaws) and a class:
#' * `continuous`: `cont` at least `continuous` (0.9), fewer than `max_thaws` (1) thaws per season and
#'   at most `outside` (0.2) of the snow days outside the season;
#' * `intermittent`: `cont` at least `intermittent` (0.7), and otherwise not continuous;
#' * `ephemeral`: `cont` below `intermittent`, or no lasting snow season in half of the years or more.
#'
#' The landscape gets the design-weighted means, the class shares, a class by the same rules applied
#' to its means, and the trend of its yearly mean continuity (least squares and Theil-Sen, per decade).
#' The thresholds are the settings `metrics$continuity` (see [kinos_settings()]).
#'
#' With `map = TRUE` and lightgbm installed, the pixel means are mapped to every valid 30 m cell with
#' the predictors of [map_snow()]: `results/maps/continuity_<series>.tif` (layers `cont`, `thaws`,
#' `out_share`, `class`: 1 continuous, 2 intermittent, 3 ephemeral). [map_summary()] adds them to the
#' summary map.
#'
#' @param ls A landscape after [reconstruct_snow()] (series `"recon"`) or [model_daily()] (`"model"`).
#' @param series `"recon"` (image years) or `"model"` (all weather years).
#' @param period Optional `c(first, last)` hydrological years.
#' @param map Map the pixel means (needs lightgbm).
#' @return A list (`annual`, `pixels`, `landscape_annual`, `summary`), invisibly; CSV in `results/`
#'   (`continuity_annual_<series>.csv.gz`, `continuity_pixels_<series>.csv`,
#'   `continuity_landscape_<series>.csv`, `continuity_summary_<series>.csv`).
#' @export
snow_continuity <- function(ls, series = c("recon", "model"), period = NULL, map = TRUE) {
  check_landscape(ls); series <- match.arg(series)
  if (series == "model" && !length(daily_years(ls, "model"))) ls <- model_daily(ls)
  yrs <- daily_years(ls, series)
  if (!is.null(period)) yrs <- yrs[yrs >= period[1] & yrs <= period[2]]
  if (!length(yrs)) stop("No daily ", series, " probabilities stored: run reconstruct_snow() (recon) or model_daily()")
  rel <- read_reliability(ls)
  if (!is.null(rel) && !model_reliable(ls, "scd")) {          # assess_reliability(): only what the images carry
    if (series == "model") { msg("%s: model continuity left out: the daily model is not reliable here", ls$site_name); return(invisible(NULL)) }
    yrs <- yrs[yrs %in% rel$years$hyear[rel$years$scd_ok]]
    if (length(yrs) < 3) { msg("%s: continuity left out: too few well-observed years", ls$site_name); return(invisible(NULL)) }
  }
  cs <- continuity_settings(ls)
  ssn <- season_of(ls)
  min_run <- ls$settings$metrics$min_run_days %||% 10
  px <- read_pixels(ls); w <- design_weights(px); n <- nrow(px)
  t0 <- Sys.time()
  ann <- lapply(yrs, function(y) {
    P <- read_daily(ls, series, y)
    if (is.null(P)) return(NULL)
    cbind(pix = px$pix, hyear = y, continuity_year(P, min_run, cs$thaw_days, ssn$regime != "aseasonal"))
  })
  ann <- as.data.frame(do.call(rbind, ann))
  yrs <- sort(unique(ann$hyear))
  # pixel means and classes
  g <- match(ann$pix, px$pix)
  mn <- function(v) as.numeric(tapply(ann[[v]], factor(g, seq_len(n)), mean, na.rm = TRUE))
  pix <- data.frame(pix = px$pix, x = px$x, y = px$y, elev = px$elev, weight = w, n_years = as.integer(table(factor(g, seq_len(n)))),
                    cont = mn("cont"), thaws = mn("thaws"), thaw_days = mn("thaw_days"), out_share = mn("out_share"),
                    no_season = mn("no_season"))
  pix$class <- continuity_class(pix$cont, pix$thaws, pix$out_share, pix$no_season, cs)
  pix$thaw_flag <- as.integer(pix$thaws >= cs$max_thaws)
  # landscape
  wm <- function(x, ww = w) { ok <- is.finite(x) & ww > 0; if (any(ok)) sum(x[ok] * ww[ok]) / sum(ww[ok]) else NA_real_ }
  la <- do.call(rbind, lapply(yrs, function(y) {
    a <- ann[ann$hyear == y, ]; ww <- w[match(a$pix, px$pix)]
    data.frame(hyear = y, cont = wm(a$cont, ww), thaws = wm(a$thaws, ww), thaw_days = wm(a$thaw_days, ww),
               out_share = wm(a$out_share, ww), no_season = wm(a$no_season, ww))
  }))
  tr <- trend_dec(la$cont, la$hyear)
  trt <- trend_dec(la$thaws, la$hyear)
  shares <- vapply(c("continuous", "intermittent", "ephemeral"), function(k) wm(as.numeric(pix$class == k)), 0)
  L <- c(cont = wm(pix$cont), thaws = wm(pix$thaws), thaw_days = wm(pix$thaw_days), out_share = wm(pix$out_share),
         no_season = wm(pix$no_season))
  summ <- data.frame(series = series, first = min(yrs), last = max(yrs), n_years = length(yrs), as.list(L),
                     class = as.character(continuity_class(L[["cont"]], L[["thaws"]], L[["out_share"]], L[["no_season"]], cs)),
                     share_continuous = shares[[1]], share_intermittent = shares[[2]], share_ephemeral = shares[[3]],
                     cont_trend = tr[["trend"]], cont_trend_se = tr[["se"]], cont_sen = tr[["sen"]], cont_mk_z = tr[["mk_z"]],
                     thaws_trend = trt[["trend"]], thaws_sen = trt[["sen"]])
  d <- analysis_dir(ls)
  write_csv_gz(ann, file.path(d, sprintf("continuity_annual_%s.csv.gz", series)))
  utils::write.csv(pix, file.path(d, sprintf("continuity_pixels_%s.csv", series)), row.names = FALSE)
  utils::write.csv(la, file.path(d, sprintf("continuity_landscape_%s.csv", series)), row.names = FALSE)
  utils::write.csv(summ, file.path(d, sprintf("continuity_summary_%s.csv", series)), row.names = FALSE)
  msg("%s: snow continuity (%s %d-%d): %s; snow-covered share of the season %.2f, %.1f thaws per season, %.0f %% of snow days outside it; pixels continuous %.0f %%, intermittent %.0f %%, ephemeral %.0f %%",
      ls$site_name, series, min(yrs), max(yrs), summ$class, L[["cont"]], L[["thaws"]], 100 * L[["out_share"]],
      100 * shares[[1]], 100 * shares[[2]], 100 * shares[[3]])
  if (summ$class != "continuous")
    msg("  the snow comes and goes: snow days (scd) are a more robust measure here than melt-out and onset dates")
  if (map) tryCatch(map_continuity(ls, pix, series), error = function(e) msg("  continuity map not made: %s", conditionMessage(e)))
  msg("  %.1f min", as.numeric(difftime(Sys.time(), t0, units = "mins")))
  invisible(list(annual = ann, pixels = pix, landscape_annual = la, summary = summ))
}

continuity_settings <- function(ls) {
  utils::modifyList(list(thaw_days = 3, continuous = 0.9, intermittent = 0.7, max_thaws = 1, outside = 0.2),
                    ls$settings$metrics$continuity %||% list())
}

# continuity metrics of one hydrological year; P [pixels x 366] snow probability
continuity_year <- function(P, min_run, thaw_days, seasonal = TRUE) {
  last <- sum(!is.na(P[1, ]))
  P <- P[, seq_len(last), drop = FALSE]
  S <- P >= 0.5
  n <- nrow(P)
  out <- matrix(NA_real_, n, 7, dimnames = list(NULL, c("onset", "sdd", "cont", "thaws", "thaw_days", "out_share", "no_season")))
  tot <- rowSums(P)
  for (i in seq_len(n)) {
    ss <- if (seasonal) snow_season(S[i, ], min_run) else c(NA, NA, NA)
    if (is.na(ss[1]) || is.na(ss[2])) {
      out[i, ] <- c(NA, NA, NA, NA, NA, if (tot[i] >= 1) 1 else NA, 1)
      next
    }
    a <- ss[1]; b <- min(ss[2], last + 1) - 1
    if (b < a) { out[i, ] <- c(ss[1], ss[2], NA, NA, NA, NA, 1); next }
    d <- a:b
    r <- rle(!S[i, d])
    th <- sum(r$values & r$lengths >= thaw_days)
    inside <- sum(P[i, d])
    out[i, ] <- c(ss[1], ss[2], mean(P[i, d]), th, sum(!S[i, d]), if (tot[i] >= 1) 1 - inside / tot[i] else NA, 0)
  }
  out
}

continuity_class <- function(cont, thaws, out_share, no_season, cs) {
  no_season[is.na(no_season)] <- 0
  k <- ifelse(is.na(cont) | no_season >= 0.5 | cont < cs$intermittent, "ephemeral",
       ifelse(cont >= cs$continuous & thaws < cs$max_thaws & (is.na(out_share) | out_share <= cs$outside),
              "continuous", "intermittent"))
  factor(k, levels = c("continuous", "intermittent", "ephemeral"))
}

# map the pixel means with the map predictors (LightGBM), results/maps/continuity_<series>.tif
map_continuity <- function(ls, pix, series) {
  if (!requireNamespace("lightgbm", quietly = TRUE)) stop("needs the lightgbm package")
  mc <- ls$settings$maps
  mp <- map_predictors(ls)
  i <- match(mp$pixels$pix, pix$pix)
  Xn <- mp$X[mp$cells, , drop = FALSE]
  cs <- continuity_settings(ls)
  pred <- function(v, lo, hi) {
    y <- pix[[v]][i]; k <- mp$ok_px & is.finite(y)
    if (sum(k) < 50) stop("too few pixels with ", v)
    pmin(pmax(stats::predict(map_model(mp$Xp[k, , drop = FALSE], y[k], mc$n_rounds, ls$settings$threads), Xn), lo), hi)
  }
  ns <- pix$no_season[i]; ns[!is.finite(ns)] <- 0
  pix$cont_f <- ifelse(is.finite(pix$cont), pix$cont, 0)    # no season = no continuity
  V <- cbind(cont = pred("cont_f", 0, 1), thaws = pred("thaws", 0, Inf), out_share = pred("out_share", 0, 1),
             no_season = if (any(ns > 0)) pred("no_season", 0, 1) else 0)
  cls <- as.integer(continuity_class(V[, "cont"], V[, "thaws"], V[, "out_share"], V[, "no_season"], cs))
  r <- terra::rast(mp$template, nlyrs = 4); names(r) <- c("cont", "thaws", "out_share", "class")
  vals <- matrix(NA_real_, terra::ncell(r), 4); vals[mp$cells, ] <- cbind(V[, 1:3], cls)
  terra::values(r) <- vals
  f <- rpath(ls, "maps", sprintf("continuity_%s.tif", series))
  write_atomic(r, f, function(x, ff) terra::writeRaster(x, ff, datatype = "FLT4S", overwrite = TRUE, filetype = "GTiff",
                                                        gdal = c("COMPRESS=DEFLATE", "PREDICTOR=3")))
  msg("  continuity map: %s", basename(f))
  invisible(f)
}
