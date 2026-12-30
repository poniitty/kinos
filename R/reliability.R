#' Which outputs are reliable enough to report
#'
#' kinos reports a result only where the images or the model can carry it. After [reconstruct_snow()]
#' this function decides, per snow metric (melt-out `sdd`, `onset`, snow days `scd`):
#'
#' * **Is the daily model reliable for it?** The out-of-fold model is compared with the reconstruction
#'   where the images pin the metric down: melt-out and onset in pixel-years whose images bracket the
#'   transition within `max_bracket_days` (a confident snowy and a confident snow-free image on either
#'   side), snow days in the better-observed half of the years. The skill is the correlation of the
#'   landscape's yearly mean anomalies (model vs reconstruction), each value taken as its departure from the
#'   pixel's own normal (its mean model value over the image years): the images bracket the melt only at the
#'   pixels that melt between two image dates, so plain yearly means would compare other pixels from year to
#'   year, and a model without any skill between years would pass. Within a bracket the reconstruction still
#'   leans on the model, which flatters this correlation a little; so the model is also compared with the
#'   images alone (`image_r`, `image_mae`: the middle of the bracket, with no part of the model in it). In
#'   runs made before version 0.0.0.9006, which compared plain yearly means, the melt-out agreed with the
#'   images as well as with the reconstruction at Kilpisjarvi and Kosciuszko (r 0.97 and 0.86 against 0.98 and
#'   0.90) and the onset did not (0.20 and 0.55 against 0.63 and 0.95), partly because an image can catch an
#'   early snowfall that did not last: the onset is the least certain result. Those values are to be made
#'   again with the anomalies. The model is reliable for a metric when
#'   it reaches `min_model_r` over at least `min_eval_years` years (with fewer years it cannot be judged
#'   and is kept). Where it is not, everything that rests on the model for that metric is left out: the
#'   model-only hindcast (`model` series and the years before the images in the `combined` series), its
#'   trends, the sensitivity and attribution runs. The reconstruction is then kept only where the images
#'   carry it (next point).
#' * **Which reconstruction years carry information?** Where the model is reliable, every year with
#'   images is kept, however few: the images anchor the model, and the model fills the gaps well. Where
#'   it is not, a pixel-year's melt-out (onset) is kept only if its images bracket the melt (the onset)
#'   within `max_bracket_days`, and a year's snow days only if it has at least `scd_min_scenes` usable
#'   scenes and lies in the dense part of the image record (from the first such year after which at least
#'   `min_dense_share` of the years have that many scenes; an isolated early year would steer a trend).
#' * **Are onset and melt-out meaningful?** Where the snow comes and goes and most of the landscape has
#'   no lasting snow season ([snow_continuity()] class `ephemeral` for more than `max_ephemeral_share` of
#'   it), onset and melt-out are left out altogether and snow days are the measure. Elsewhere they are
#'   kept everywhere (with `drop_ephemeral_pixels = TRUE` they are left out for the ephemeral pixels).
#'
#' [read_annual()] (and so the trends, maps and analyses built on it) and [landscape_snow()] apply these
#' decisions; `read_annual(ls, reliable = FALSE)` gives everything. The thresholds are the settings
#' `reliability` (see [kinos_settings()]); `reliability = list(enabled = FALSE)` keeps everything.
#'
#' @param ls A landscape after [reconstruct_snow()].
#' @return A list (`metrics`, `years`, `season_ok`, `share_ephemeral`), invisibly;
#'   `results/diagnostics/reliability.csv` (per metric: skill, years used, decision and why),
#'   `results/diagnostics/reliability_years.csv` (per year: usable scenes, whether its snow days count)
#'   and `results/diagnostics/reliability_pixel_years.csv.gz` (per pixel and year: whether its melt-out and
#'   onset are bracketed by images).
#' @export
assess_reliability <- function(ls) {
  check_landscape(ls)
  rs <- reliability_settings(ls)
  px <- read_pixels(ls); n <- nrow(px)
  obs <- readRDS(lpath(ls, "obs.rds"))
  rm_sc <- removed_scenes(ls); if (length(rm_sc)) obs <- obs[!obs$scene %in% rm_sc, ]
  # ---- image brackets of the melt and the onset, per pixel and year
  br <- do.call(rbind, lapply(split(obs, obs$hyear), function(o) {
    m <- transition_bracket(o, n, 123, 366, snow_first = TRUE)
    s <- transition_bracket(o, n, 1, 182, snow_first = FALSE)
    data.frame(pix = px$pix, hyear = o$hyear[1], melt_bracket = m$hi - m$lo, onset_bracket = s$hi - s$lo,
               melt_mid = (m$lo + m$hi) / 2, onset_mid = (s$lo + s$hi) / 2)
  }))
  br$sdd_ok <- !is.na(br$melt_bracket) & br$melt_bracket <= rs$max_bracket_days
  br$onset_ok <- !is.na(br$onset_bracket) & br$onset_bracket <= rs$max_bracket_days
  # ---- usable scenes per year, and the share of pixels whose melt (onset) the images bracket
  yrs <- data.frame(hyear = sort(unique(obs$hyear)))
  yrs$n_scenes <- as.integer(tapply(obs$scene, obs$hyear, function(x) length(unique(x)))[as.character(yrs$hyear)])
  yrs$scd_ok <- yrs$n_scenes >= rs$scd_min_scenes
  # an isolated well-observed year far before the others would steer a trend alone: the years count from
  # the first one after which at least min_dense_share of the calendar years are well observed
  ok_y <- yrs$hyear[yrs$scd_ok]
  dense_from <- if (length(ok_y)) {
    last <- max(ok_y)
    cand <- ok_y[vapply(ok_y, function(y) sum(ok_y >= y) / (last - y + 1) >= rs$min_dense_share, logical(1))]
    if (length(cand)) min(cand) else max(ok_y)
  } else NA_integer_
  yrs$scd_ok <- yrs$scd_ok & !is.na(dense_from) & yrs$hyear >= dense_from
  yrs$sdd_bracketed <- as.numeric(tapply(br$sdd_ok, br$hyear, mean)[as.character(yrs$hyear)])
  yrs$onset_bracketed <- as.numeric(tapply(br$onset_ok, br$hyear, mean)[as.character(yrs$hyear)])
  # ---- how continuous the snow is
  cont <- tryCatch(suppressMessages(snow_continuity(ls, "recon", map = FALSE)), error = function(e) NULL)
  if (is.null(cont)) {                                  # no daily data stored: an earlier continuity result
    f1 <- rfile(ls, "continuity_summary_recon.csv"); f2 <- rfile(ls, "continuity_pixels_recon.csv")
    if (file.exists(f1) && file.exists(f2)) cont <- list(summary = read_csv_any(f1), pixels = read_csv_any(f2))
  }
  share_eph <- if (is.null(cont)) NA_real_ else cont$summary$share_ephemeral
  eph_pix <- if (is.null(cont)) character(0) else as.character(cont$pixels$pix[cont$pixels$class %in% "ephemeral"])
  season_ok <- is.na(share_eph) || share_eph <= rs$max_ephemeral_share
  # ---- model skill per metric, where the images pin the metric down
  rc <- read_csv_any(rfile(ls, "annual_recon.csv.gz")); md <- read_csv_any(rfile(ls, "annual_model.csv.gz"))
  x <- merge(rc[, c("pix", "hyear", "sdd", "onset", "scd")], md[, c("pix", "hyear", "sdd", "onset", "scd")],
             by = c("pix", "hyear"), suffixes = c("", "_m"))
  x <- merge(x, br[, c("pix", "hyear", "sdd_ok", "onset_ok", "melt_mid", "onset_mid")], by = c("pix", "hyear"), all.x = TRUE)
  well <- yrs$hyear[yrs$n_scenes >= stats::median(yrs$n_scenes)]
  skill <- function(v) {
    keep <- switch(v, sdd = x$sdd_ok %in% TRUE, onset = x$onset_ok %in% TRUE, scd = x$hyear %in% well)
    metric_skill(x, v, keep, img = switch(v, sdd = x$melt_mid, onset = x$onset_mid, scd = NA_real_), n_pix = n)
  }
  met <- do.call(rbind, lapply(c("sdd", "onset", "scd"), function(v) {
    k <- skill(v)
    judged <- is.finite(k[["r"]]) && k[["n_years"]] >= rs$min_eval_years
    ok <- !judged || k[["r"]] >= rs$min_model_r
    season <- v == "scd" || season_ok
    why <- if (!season) sprintf("snow comes and goes: %.0f %% of the landscape ephemeral (> %.0f %%): no %s", 100 * share_eph,
                                100 * rs$max_ephemeral_share, if (v == "sdd") "melt-out" else "onset") else
           if (!judged) sprintf("model skill not judged (%d evaluation years < %d): kept", k[["n_years"]], rs$min_eval_years) else
           if (ok) sprintf("model reliable (r %.2f >= %.2f over %d years)", k[["r"]], rs$min_model_r, k[["n_years"]]) else
             sprintf("model not reliable (r %.2f < %.2f over %d years): no hindcast; reconstruction only where images carry it",
                     k[["r"]], rs$min_model_r, k[["n_years"]])
    data.frame(metric = v, model_r = k[["r"]], eval_years = k[["n_years"]], model_mae = k[["mae"]],
               image_r = k[["image_r"]], image_mae = k[["image_mae"]], model_ok = ok, season_ok = season, reason = why)
  }))
  rel <- list(metrics = met, years = yrs, season_ok = season_ok, share_ephemeral = share_eph, dense_from = dense_from,
              ephemeral_pix = eph_pix, settings = rs)
  utils::write.csv(met, rpath(ls, "diagnostics", "reliability.csv"), row.names = FALSE)
  utils::write.csv(yrs, rpath(ls, "diagnostics", "reliability_years.csv"), row.names = FALSE)
  write_csv_gz(br, rpath(ls, "diagnostics", "reliability_pixel_years.csv.gz"))
  saveRDS(rel, lpath(ls, "reliability.rds"))
  for (i in seq_len(nrow(met))) msg("%s: %s: %s%s", ls$site_name, met$metric[i], met$reason[i],
    if (is.finite(met$image_r[i])) sprintf("; against the images alone r %.2f, MAE %.1f d", met$image_r[i], met$image_mae[i]) else "")
  if (!rs$enabled) msg("  (the reliability rules are switched off: everything is reported)")
  invisible(rel)
}

# Skill of the out-of-fold model for metric v in the pixel-years `keep` of x (columns pix, hyear, <v> =
# reconstruction, <v>_m = model; img = the images' own value, the middle of the bracket): the correlation of
# the landscape's yearly mean ANOMALIES. Every value is first taken as its departure from the pixel's own
# normal (its mean out-of-fold model value over all image years). Without this the yearly means compare
# different pixels: the images bracket the melt only at the pixels that melt between two image dates, so a
# year with late images is a year of late-melting pixels in the model, the reconstruction and the images
# alike, and a model without any skill between years reached r 0.9 (simulated: 1000 pixels whose mean
# melt-out spreads by 20 days, years by 7 days, 2-22 images a year; with the anomalies r is 0).
# Returns c(r, n_years, mae, image_r, image_mae).
metric_skill <- function(x, v, keep, img = NA_real_, n_pix = length(unique(x$pix)), min_rows = 30) {
  vm <- paste0(v, "_m")
  none <- c(r = NA, n_years = 0, mae = NA, image_r = NA, image_mae = NA)
  dated <- function(z) if (v == "scd") z else ifelse(z < 367, z, NA_real_)
  normal <- tapply(dated(x[[vm]]), x$pix, mean, na.rm = TRUE)
  a <- data.frame(pix = x$pix, hyear = x$hyear, o = x[[v]], p = x[[vm]], i = rep_len(img, nrow(x)))
  a$ref <- as.numeric(normal[as.character(a$pix)])
  a <- a[keep & is.finite(a$o) & is.finite(a$p) & is.finite(a$ref), , drop = FALSE]
  if (v != "scd") a <- a[a$o < 367 & a$p < 367, , drop = FALSE]
  if (nrow(a) < min_rows) return(none)
  ly <- stats::aggregate(data.frame(o = a$o - a$ref, p = a$p - a$ref, i = a$i - a$ref), by = list(hyear = a$hyear), FUN = mean)
  ny <- table(a$hyear); ly <- ly[ny[as.character(ly$hyear)] >= max(10, 0.05 * n_pix), , drop = FALSE]
  r <- function(b) if (nrow(ly) >= 3 && all(is.finite(b))) suppressWarnings(stats::cor(b, ly$p)) else NA
  c(r = r(ly$o), n_years = nrow(ly), mae = mean(abs(a$o - a$p)), image_r = r(ly$i), image_mae = mean(abs(a$i - a$p)))
}

reliability_settings <- function(ls) {
  utils::modifyList(kinos_defaults()$reliability, ls$settings$reliability %||% list())
}

# the stored decisions, or NULL (not assessed, or switched off)
read_reliability <- function(ls) {
  f <- lpath(ls, "reliability.rds")
  if (!file.exists(f) || !isTRUE(reliability_settings(ls)$enabled)) return(NULL)
  readRDS(f)
}

# is the model reliable for these metrics (TRUE where not assessed)?
model_reliable <- function(ls, metrics = c("sdd", "onset", "scd")) {
  rel <- read_reliability(ls)
  if (is.null(rel)) return(TRUE)
  m <- rel$metrics[rel$metrics$metric %in% metrics, ]
  all(m$model_ok & m$season_ok)
}

# set unreliable metrics to NA in an annual table of read_annual()
apply_reliability <- function(an, series, rel, ls) {
  if (is.null(rel) || !nrow(an)) return(an)
  M <- rel$metrics; ok <- function(v, col) isTRUE(M[[col]][M$metric == v])
  py <- NULL
  img <- if (series == "model") rep(FALSE, nrow(an)) else if (series == "recon") rep(TRUE, nrow(an)) else an$source == "reconstruction"
  for (v in c("sdd", "onset", "scd")) {
    if (!(v %in% names(an))) next
    drop <- rep(FALSE, nrow(an))
    if (v != "scd") {
      if (!ok(v, "season_ok")) drop <- rep(TRUE, nrow(an)) else
        if (isTRUE(rel$settings$drop_ephemeral_pixels)) drop <- as.character(an$pix) %in% rel$ephemeral_pix
    }
    if (!ok(v, "model_ok")) {
      drop <- drop | !img                                   # the hindcast rests on the model
      if (any(img)) {
        if (v == "scd") {
          drop[img] <- drop[img] | !(an$hyear[img] %in% rel$years$hyear[rel$years$scd_ok])
        } else {
          if (is.null(py)) py <- read_csv_any(rpath(ls, "diagnostics", "reliability_pixel_years.csv.gz"))
          k <- paste(py$pix, py$hyear)[py[[paste0(v, "_ok")]]]
          drop[img] <- drop[img] | !(paste(an$pix, an$hyear)[img] %in% k)
        }
      }
    }
    an[[v]][drop] <- NA
  }
  an
}

# split of the dated confident observations of each pixel into "before / after" a transition (snow to
# snow-free for the melt, snow-free to snow for the onset), with the fewest contradictions
transition_bracket <- function(ob, n_pix, from, to, snow_first, conf = 0.8) {
  lo <- rep(NA_real_, n_pix); hi <- rep(NA_real_, n_pix)
  ok <- ob$hday >= from & ob$hday <= to & (ob$y >= conf | ob$y <= 1 - conf)
  if (!any(ok)) return(data.frame(lo = lo, hi = hi))
  e <- ob[ok, c("pix", "hday", "y")]; e <- e[order(e$pix, e$hday), ]
  for (sp in split(e, e$pix)) {
    a <- if (snow_first) sp$y >= conf else sp$y <= 1 - conf
    if (all(a) || !any(a)) next
    k <- seq_len(length(a) - 1)
    cost <- cumsum(!a)[k] + (sum(a) - cumsum(a)[k])
    best <- k[cost == min(cost)]
    lo[sp$pix[1]] <- sp$hday[best[1]]; hi[sp$pix[1]] <- sp$hday[best[length(best)] + 1]
  }
  data.frame(lo = lo, hi = hi)
}

# landscape tables of landscape_snow() (columns series, hyear and metric columns): unreliable values NA,
# rows of an unreliable hindcast dropped. The landscape's melt-out (onset) of a reconstruction year
# counts where the images bracket it in at least half of the pixels.
filter_landscape <- function(tab, rel, first_recon, cols = list(scd = c("snow_days", "min_cover", "cover"),
                                                               sdd = c("melt90", "melt50", "melt10"), onset = "onset50")) {
  if (is.null(rel) || is.null(tab) || !nrow(tab)) return(tab)
  M <- rel$metrics; ok <- function(v, col) isTRUE(M[[col]][M$metric == v])
  src <- if ("series" %in% names(tab)) tab$series else tab$source
  hind <- src == "model" | (src == "combined" & tab$hyear < first_recon)
  for (v in names(cols)) {
    cc <- intersect(cols[[v]], names(tab)); if (!length(cc)) next
    drop <- if (!ok(v, "season_ok")) rep(TRUE, nrow(tab)) else rep(FALSE, nrow(tab))
    if (!ok(v, "model_ok")) {
      yok <- if (v == "scd") rel$years$hyear[rel$years$scd_ok] else
        rel$years$hyear[rel$years[[paste0(v, "_bracketed")]] >= 0.5]
      drop <- drop | hind | !(tab$hyear %in% yok)
    }
    for (k in cc) tab[[k]][drop] <- NA
  }
  # rows of the hindcast whose metrics are all left out
  keep <- !hind | rowSums(!is.na(tab[, intersect(unlist(cols), names(tab)), drop = FALSE])) > 0
  tab[keep, , drop = FALSE]
}
