# ---- annual metrics from daily snow probabilities ------------------------------------------------------

# Snow season of one pixel-year from a logical daily snow series (TRUE = snow-covered), defined by the
# two snow-free periods that bracket it, so that a winter thaw cannot split the season:
#   1  snow events shorter than min_run days are transient (ignored)
#   2  melt-out = first day of the summer snow-free period (starting on or after melt_from and running
#      to the end of the year; if the year ends with new snow, the longest snow-free period of at least
#      min_free days starting on or after melt_from); none while snow lies at the end = survived (367)
#   3  onset = first day after the autumn snow-free period; 1 if the year starts snow-covered
# Returns c(onset, sdd, season_len); NA when the year has no lasting snow.
snow_season <- function(s, min_run = 10, min_free = 30, melt_from = 123, onset_to = 182) {
  n <- length(s)
  r <- rle(s)
  r$values[r$values & r$lengths < min_run] <- FALSE
  s2 <- inverse.rle(r)
  if (!any(s2)) return(c(NA_real_, NA_real_, NA_real_))
  r <- rle(s2); ends <- cumsum(r$lengths); starts <- ends - r$lengths + 1
  free <- which(!r$values)
  cand <- free[starts[free] >= melt_from]
  to_end <- cand[ends[cand] == n]
  sdd <- if (length(to_end)) starts[to_end[1]] else {
    long <- cand[r$lengths[cand] >= min_free]
    if (length(long)) starts[long[which.max(r$lengths[long])]] else if (s2[n]) 367 else NA_real_
  }
  onset <- if (s2[1]) 1 else {
    f1 <- free[starts[free] == 1]
    if (length(f1) && ends[f1] < onset_to) ends[f1] + 1 else starts[which(r$values)[1]]
  }
  c(onset, sdd, if (!is.na(sdd) && !is.na(onset)) sdd - onset else NA_real_)
}

# Annual metrics of one hydrological year; P: [n_pix x 366] snow probability (NA on day 366 of short
# years). sdd = melt-out day, onset = onset day (days of the hydrological year), scd = expected number
# of snow-covered days (sum of the daily probabilities). Melt-out and onset are NA in the aseasonal regime.
annual_metrics <- function(P, min_run = 10, min_free = 30, melt_from = 123, onset_to = 182,
                           start_month = 9L, seasonal = TRUE) {
  n <- nrow(P)
  last <- sum(!is.na(P[1, ]))
  snow <- P[, seq_len(last), drop = FALSE] >= 0.5
  ss <- if (seasonal) vapply(seq_len(n), function(i) snow_season(snow[i, ], min_run, min_free, melt_from, onset_to), numeric(3)) else
    matrix(NA_real_, 3, n)
  data.frame(sdd = ss[2, ], onset = ss[1, ], scd = rowSums(P[, seq_len(last), drop = FALSE]))
}

#' Annual snow metrics of the sampled pixels
#'
#' @param ls A landscape after [fit_snow_model()] (and [reconstruct_snow()]).
#' @param series `"combined"` (default): the reconstruction in the years with observations and the
#'   model-only hindcast in the other years, the hindcast shifted per pixel by its mean difference to
#'   the reconstruction in the years both exist, so the series has no step where the images begin;
#'   `"recon"`: the reconstruction only; `"model"`: the model-only series of all years (consistent
#'   through time, but not anchored to the images).
#' @param reliable TRUE (default): values that [assess_reliability()] found unreliable are NA (the
#'   hindcast of a metric the model cannot reproduce, reconstruction years without the images to carry
#'   it, onset and melt-out where the snow comes and goes); FALSE: everything.
#' @return A data frame: `pix`, `hyear` (hydrological year, named by the year it ends in), `sdd`
#'   (melt-out, day of the hydrological year; 367 = the snow survived the year), `onset` (day of the
#'   hydrological year) and `scd` (snow-covered days), and for `"combined"` the column `source`.
#' @export
read_annual <- function(ls, series = c("combined", "recon", "model"), reliable = TRUE) {
  series <- match.arg(series)
  fm <- rfile(ls, "annual_model.csv.gz"); fr <- rfile(ls, "annual_recon.csv.gz")
  if (series != "recon" && !file.exists(fm)) stop("Run fit_snow_model() first")
  if (series != "model" && !file.exists(fr)) stop("Run reconstruct_snow() first")
  rel <- if (reliable) read_reliability(ls) else NULL
  out <- if (series == "model") read_csv_any(fm) else if (series == "recon") read_csv_any(fr) else
    splice_series(read_csv_any(fm), read_csv_any(fr))
  apply_reliability(out, series, rel, ls)
}

# model-only years shifted per pixel by the mean (reconstruction - model) over the years both exist
splice_series <- function(md, rc) {
  both <- merge(md, rc, by = c("pix", "hyear"), suffixes = c("_m", "_r"))
  out <- md[!paste(md$pix, md$hyear) %in% paste(rc$pix, rc$hyear), ]
  for (v in c("sdd", "onset", "scd")) {
    d <- pmin(both[[paste0(v, "_r")]], 367) - pmin(both[[paste0(v, "_m")]], 367)
    off <- tapply(d, both$pix, mean, na.rm = TRUE)
    o <- off[as.character(out$pix)]; o[is.na(o)] <- 0
    x <- out[[v]]
    adj <- if (v == "sdd") ifelse(x >= 367, 367, pmin(x + o, 367)) else if (v == "onset") pmax(x + o, 1) else pmax(x + o, 0)
    out[[v]] <- adj
  }
  out$source <- "model (offset-adjusted)"
  rc$source <- "reconstruction"
  res <- rbind(out[, c("pix", "hyear", "sdd", "onset", "scd", "source")], rc[, c("pix", "hyear", "sdd", "onset", "scd", "source")])
  res[order(res$hyear, res$pix), ]
}
