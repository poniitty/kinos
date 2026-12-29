#' Fit the daily snow model and hindcast
#'
#' One LightGBM model for all sampled pixels predicts the daily snow probability from the weather
#' memories at the pixel's elevation band, a pixel-calibrated degree-day snowpack, the pixel's static
#' context and its seasonal snow pattern in other years (monthly climatology), with monotone
#' constraints (more snow memory = more snow, more degree days = less snow).
#'
#' **Cross-fitting.** The years with observations are split into `n_folds` interleaved year blocks.
#' Each year is predicted by the model of the fold that never saw it; these model curves are what
#' [reconstruct_snow()] anchors to the observations, and their skill on the left-out years is an
#' honest estimate. Everything learned from the observations is learned within the fold: the
#' pixel snowpack parameters (accumulation multiplier and melt factor, from the training years only)
#' and the pixel climatology (training years only; for a training row, also without its own year).
#' The number of boosting rounds is the minimum of the mean cross-validation curve of the folds
#' (one value shared by all folds, as in `lightgbm::lgb.cv()`).
#'
#' **Hindcast.** Years without observations (before the images, or gaps) are predicted by the model
#' trained on all years, with the climatology and snowpack parameters of all years. With the setting
#' `fold_spread = TRUE` every fold model also predicts every year, and the spread of their annual
#' metrics is kept as an uncertainty estimate (`results/diagnostics/annual_model_folds.csv.gz`; K times
#' the prediction time).
#'
#' **Skill.** The out-of-fold predictions are scored against a baseline that knows the pixel's normal
#' season but not the weather: its mean snow probability in that calendar month in the training years.
#' The skill score `1 - Brier / Brier(baseline)` is 0 for no improvement over the normal season and 1 for
#' a perfect prediction. `results/diagnostics/model_cv.csv` gives it per year block; `results/diagnostics/model_skill.csv` per season (onset season:
#' the first four months of the hydrological year; melt season: months 7-11) and per melt-timing class of
#' the pixels (terciles of the long-term snow-cover duration: early, intermediate, late).
#'
#' @param ls A landscape after [prepare_observations()] and [prepare_weather()].
#' @param curves FALSE: fit the cross-fitted models and write the skill diagnostics (`model_cv.csv`,
#'   `model_skill.csv`, `model_oof.csv.gz`) only, to compare settings quickly; the step is not marked done.
#' @return The landscape, invisibly. In its folder: `results/annual_model.csv.gz` (model-only melt-out, onset
#'   and snow-day sum per pixel and year, out-of-fold, all hindcast years), `curves/` (model curves of the years with
#'   observations, for [reconstruct_snow()]), `model/` (the models and what a projection with other weather
#'   needs) and the skill tables above.
#' @export
fit_snow_model <- function(ls, curves = TRUE) {
  check_landscape(ls)
  if (!requireNamespace("lightgbm", quietly = TRUE)) stop("fit_snow_model() needs the lightgbm package")
  s <- ls$settings; sm <- s$model; sw <- s$weather
  set.seed(s$seed)
  ssn <- season_of(ls)
  pixels <- read_pixels(ls)
  obs <- readRDS(lpath(ls, "obs.rds"))
  W <- readRDS(lpath(ls, "features.rds"))
  if (!is.null(W$weather_settings)) sw <- W$weather_settings      # with the chosen ablation parameters
  abl <- W$raw$abl %||% W$raw$pdd
  removed <- removed_scenes(ls)
  if (length(removed)) obs <- obs[!obs$scene %in% removed, ]
  n_pix <- nrow(pixels)
  obs <- obs[obs$date %in% W$dates, ]
  obs$day <- match(obs$date, W$dates)
  years <- sort(unique(obs$hyear))
  nY <- length(years)
  obs$yi <- match(obs$hyear, years)
  K <- min(sm$n_folds, nY)
  fold_of_year <- (seq_len(nY) - 1L) %% K + 1L
  obs$fold <- fold_of_year[obs$yi]
  dir.create(lpath(ls, "model"), showWarnings = FALSE)
  dir.create(lpath(ls, "curves"), showWarnings = FALSE)
  msg("%s: %d pixels, %d observations in %d years, %d folds", ls$site_name, n_pix, nrow(obs), nY, K)

  # ---- pixel snowpacks: squared errors of every parameter pair, summed per pixel and year (one pass)
  start <- match(hydro_start(min(years) - 1L, ssn$start), W$dates)
  if (is.na(start)) start <- 1L
  msg("Pixel snowpacks: %d parameter pairs", length(sw$bucket_m_grid) * length(sw$bucket_f_grid))
  BB <- bucket_errors(W$raw$snowf, abl, pixels$band, obs, sw$bucket_m_grid, sw$bucket_f_grid, start, nY)
  bucket_for <- function(yy) {          # parameters from the years yy, and the snowpack series
    par <- bucket_choose(BB, yy, n_pix)
    list(par = par, pb = pixel_bucket(W$raw$snowf, abl, pixels$band, par$m, par$f))
  }

  # ---- features
  base <- feature_base(W, pixels, obs$pix, obs$day)
  fn <- c(colnames(base), "pix_bucket", sprintf("clim_%02d", 1:12))
  params <- utils::modifyList(sm$lgb_params, list(num_threads = s$threads, seed = s$seed,
    monotone_constraints = monotone_vector(fn), monotone_constraints_method = "intermediate"))
  # sensor offsets (logit) of the observations: 0 unless the sensor correction is on (see sensor_effects())
  obs$off <- obs_offset(ls, obs)
  if (any(obs$off != 0)) msg("Sensor correction: observation offsets %.2f to %.2f (logit), %.0f %% non-zero",
                             min(obs$off), max(obs$off), 100 * mean(obs$off != 0))
  dset <- function(X, rows) lightgbm::lgb.Dataset(X[rows, , drop = FALSE], label = obs$y[rows], weight = obs$w[rows],
                                                 init_score = obs$off[rows], categorical_feature = "esalc", free_raw_data = FALSE)
  fold_X <- function(bk, clim) cbind(base, pix_bucket = bk$pb[cbind(obs$day, obs$pix)], clim(obs$pix, obs$yi))

  # ---- folds: model, its validation curve on the left-out years
  fold_models <- vector("list", K); fold_bk <- vector("list", K); fold_clim <- vector("list", K); curves_cv <- list()
  for (f in seq_len(K)) {
    tr <- which(obs$fold != f); te <- which(obs$fold == f)
    bk <- bucket_for(which(fold_of_year != f))
    clim <- make_climatology(obs[tr, ], n_pix, nY)
    X <- fold_X(bk, clim)
    dtr <- dset(X, tr)
    dva <- lightgbm::lgb.Dataset.create.valid(dtr, X[te, , drop = FALSE], label = obs$y[te], weight = obs$w[te],
                                              init_score = obs$off[te])
    m <- lightgbm::lgb.train(params, dtr, nrounds = sm$max_rounds, valids = list(val = dva),
                             early_stopping_rounds = sm$early_stop, verbose = -1)
    curves_cv[[f]] <- unlist(m$record_evals$val[[1]]$eval)
    fold_models[[f]] <- lean_booster(m); fold_bk[[f]] <- bk$par; fold_clim[[f]] <- clim
    msg("  fold %d/%d: best round %d", f, K, m$best_iter)
    rm(m, X, dtr, dva); invisible(gc())
  }
  L <- min(lengths(curves_cv))
  mean_curve <- Reduce(`+`, lapply(curves_cv, `[`, seq_len(L))) / K
  n_rounds <- max(50L, which.min(mean_curve))
  for (f in seq_len(K)) if (fold_models[[f]]$current_iter() < n_rounds) {   # (not expected: L >= n_rounds)
    stop("fold model shorter than the chosen number of rounds")
  }
  msg("Boosting rounds: %d (minimum of the mean validation curve)", n_rounds)
  # every fold stops by itself, so the mean curve ends where the first fold stopped: if its minimum lies at
  # that end, the other folds were still improving and the common number of rounds is cut short
  if (which.min(mean_curve) >= L - 1L && L < sm$max_rounds && diff(range(lengths(curves_cv))) > sm$early_stop)
    msg("  (the mean curve was still falling where the first fold stopped, at round %d; the folds stopped at rounds %s: a larger early_stop lets them agree)",
        L, paste(lengths(curves_cv), collapse = ", "))

  # out-of-fold skill at the observations, against a baseline: the pixel's mean snow probability in that
  # calendar month in the training years (its climatology)
  oof_p <- rep(NA_real_, nrow(obs)); oof_p0 <- oof_p
  for (f in seq_len(K)) {
    te <- which(obs$fold == f)
    bk <- list(pb = pixel_bucket(W$raw$snowf, abl, pixels$band, fold_bk[[f]]$m, fold_bk[[f]]$f))
    Xte <- as.matrix(fold_X(bk, fold_clim[[f]])[te, , drop = FALSE])
    oof_p[te] <- stats::plogis(stats::predict(fold_models[[f]], Xte, num_iteration = n_rounds, type = "raw") + obs$off[te])
    oof_p0[te] <- Xte[cbind(seq_along(te), match(sprintf("clim_%02d", obs$month[te]), colnames(Xte)))]
  }
  cv <- skill_table(obs, oof_p, oof_p0, list(fold = obs$fold))
  cv$years <- vapply(cv$fold, function(f) paste(years[fold_of_year == f], collapse = " "), "")
  all <- skill_table(obs, oof_p, oof_p0, list(fold = rep(0L, nrow(obs))))
  all$fold <- NA_integer_; all$years <- "all"
  cv <- rbind(cv, all)[, c("fold", "years", "n", "brier", "brier_base", "skill", "accuracy")]
  utils::write.csv(cv, rpath(ls, "diagnostics", "model_cv.csv"), row.names = FALSE)
  # every observation's out-of-fold prediction and baseline, for checks by pixel, elevation or date
  write_csv_gz(data.frame(pix = pixels$pix[obs$pix], date = obs$date, fold = obs$fold, y = obs$y, w = obs$w,
                          p = round(oof_p, 4), p_base = round(oof_p0, 4)), rpath(ls, "diagnostics", "model_oof.csv.gz"))
  # by season and by melt timing of the pixels (terciles of the long-term snow-cover duration)
  hm <- (obs$month - ssn$start) %% 12L + 1L
  season <- ifelse(hm <= 4, "onset season", ifelse(hm >= 7 & hm <= 11, "melt season", "other"))
  timing <- melt_timing_class(pixels)[obs$pix]
  sk <- rbind(skill_table(obs, oof_p, oof_p0, list(season = rep("all", nrow(obs)), melt_timing = timing)),
              skill_table(obs, oof_p, oof_p0, list(season = season, melt_timing = timing)),
              skill_table(obs, oof_p, oof_p0, list(season = season, melt_timing = rep("all", nrow(obs)))),
              skill_table(obs, oof_p, oof_p0, list(season = rep("all", nrow(obs)), melt_timing = rep("all", nrow(obs)))))
  sk <- sk[sk$season != "other", ]
  utils::write.csv(sk, rpath(ls, "diagnostics", "model_skill.csv"), row.names = FALSE)
  msg("Out-of-fold skill: Brier %.4f (baseline %.4f, skill score %.2f), accuracy %.3f", all$brier, all$brier_base,
      all$skill, all$accuracy)
  ms <- sk[sk$season == "melt season" & sk$melt_timing != "all", ]
  if (nrow(ms)) msg("  melt season, skill score: %s", paste(sprintf("%s %.2f", ms$melt_timing, ms$skill), collapse = ", "))
  if (!curves) return(invisible(ls))     # skill only: no full model, no curves, the step is not marked done

  # ---- full model: all years
  bk_full <- bucket_for(seq_len(nY))
  clim_full <- make_climatology(obs, n_pix, nY)
  X <- fold_X(bk_full, clim_full)
  full_model <- lean_booster(lightgbm::lgb.train(params, dset(X, seq_len(nrow(obs))), nrounds = round(n_rounds * 1.1), verbose = -1))
  rm(X, base); invisible(gc())

  # ---- save the models and what a projection needs
  for (f in seq_len(K)) lightgbm::lgb.save(fold_models[[f]], lpath(ls, "model", sprintf("gbm_fold%d.txt", f)), num_iteration = n_rounds)
  lightgbm::lgb.save(full_model, lpath(ls, "model", "gbm_full.txt"))
  strip_clim <- function(cl) { e <- environment(cl); rm(list = intersect("obs", ls(e)), envir = e); cl }
  saveRDS(list(years = years, fold_of_year = fold_of_year, n_rounds = n_rounds, features = fn,
               clim_full = strip_clim(clim_full), clim_folds = lapply(fold_clim, strip_clim),
               bucket_full = bk_full$par, bucket_folds = fold_bk, bands = W$bands, z_ref = W$z_ref, lat = W$lat,
               weather_daily = W$daily, hydro_start_month = ssn$start, weather_settings = sw),
          lpath(ls, "model", "kit.rds"))
  clear_daily(ls, "model")               # of an earlier model; model_daily() makes them again

  # ---- model curves and model-only annual metrics
  hy <- seq(W$years[1], W$years[2])
  am <- function(E) annual_metrics(stats::plogis(E), s$metrics$min_run_days, start_month = ssn$start,
                                   seasonal = ssn$regime != "aseasonal")
  ann <- list(); spread <- list()
  for (f in seq_len(K)) {
    pb <- pixel_bucket(W$raw$snowf, abl, pixels$band, fold_bk[[f]]$m, fold_bk[[f]]$f)
    own <- years[fold_of_year == f]
    yy <- if (isTRUE(sm$fold_spread)) hy else own
    for (y in yy) {
      yi <- if (y %in% own) match(y, years) else NA_integer_
      E <- model_curve_year(y, W, pixels, fold_clim[[f]], pb, fold_models[[f]], ssn$start, yi, n_rounds)
      a <- am(E)
      if (y %in% own) {
        saveRDS(matrix(as.integer(round(100 * E)), nrow(E)), lpath(ls, "curves", sprintf("curve_%d.rds", y)))
        ann[[as.character(y)]] <- data.frame(pix = pixels$pix, hyear = y, a[, c("sdd", "onset", "scd")])
      }
      if (isTRUE(sm$fold_spread)) spread[[paste(f, y)]] <- data.frame(fold = f, pix = pixels$pix, hyear = y, a[, c("sdd", "onset", "scd")])
    }
    msg("  fold %d/%d: curves of %d year(s)", f, K, length(yy))
  }
  rest <- setdiff(hy, years)
  for (y in rest) {
    E <- model_curve_year(y, W, pixels, clim_full, bk_full$pb, full_model, ssn$start, NA_integer_, NULL)
    ann[[as.character(y)]] <- data.frame(pix = pixels$pix, hyear = y, am(E)[, c("sdd", "onset", "scd")])
  }
  msg("  full model: %d year(s) without observations", length(rest))
  ann <- do.call(rbind, ann); ann <- ann[order(ann$hyear, ann$pix), ]
  write_csv_gz(ann, rpath(ls, "annual_model.csv.gz"))
  if (length(spread)) write_csv_gz(do.call(rbind, spread), rpath(ls, "diagnostics", "annual_model_folds.csv.gz"))
  invisible(mark_done(ls, "model", n_rounds = n_rounds, brier = cv$brier[nrow(cv)], years = range(hy)))
}

# A trained booster keeps its training and validation data (with their raw matrices) alive; a copy
# made from the model text holds only the trees (several GB less with six folds).
lean_booster <- function(m) {
  out <- lightgbm::lgb.load(model_str = m$save_model_to_string(num_iteration = m$current_iter()))
  out$best_iter <- m$best_iter
  out
}

# ---- pixel-calibrated degree-day snowpack -------------------------------------------------------------
#   swe_i(t) = max(0, swe_i(t-1) + m_i * snowfall(t, band_i) - f_i * A(t, band_i))
# A: the ablation index (positive degree days, plus sunshine and dry air where chosen: ablation_index())
# m_i (accumulation: drift-fed snowbeds > 1, scoured ridges < 1) and f_i (melt factor) are chosen per
# pixel from a grid so that 1 - exp(-swe / 10) best matches the pixel's snow labels (weighted Brier score)
pixel_bucket <- function(snowf, pdd, band, m, f) {
  out <- matrix(0L, nrow(snowf), length(band)); s <- numeric(length(band))
  for (t in seq_len(nrow(snowf))) {
    s <- pmin(pmax(0, s + m * snowf[t, band] - f * pdd[t, band]), 20000)
    out[t, ] <- as.integer(round(s))
  }
  out
}

# weighted squared errors of every parameter pair, summed per (pixel, year): one pass over the days.
# Returns list(E = [(yi - 1) * n_pix + pix, pair], N = counts, combos)
bucket_errors <- function(snowf, pdd, band, obs, m_grid, f_grid, start_day, nY) {
  combos <- expand.grid(m = m_grid, f = f_grid)
  n_pix <- length(band); nC <- nrow(combos)
  S <- matrix(0, n_pix, nC)
  M <- matrix(combos$m, n_pix, nC, byrow = TRUE); Fm <- matrix(combos$f, n_pix, nC, byrow = TRUE)
  E <- matrix(0, n_pix * nY, nC)
  by_day <- split(seq_len(nrow(obs)), obs$day)
  for (t in start_day:max(obs$day)) {
    S[] <- pmin(pmax(S + M * snowf[t, band] - Fm * pdd[t, band], 0), 20000)
    r <- by_day[[as.character(t)]]
    if (!is.null(r)) {
      p <- 1 - exp(-S[obs$pix[r], , drop = FALSE] / 10)
      g <- rowsum(obs$w[r] * (p - obs$y[r])^2, (obs$yi[r] - 1L) * n_pix + obs$pix[r])
      idx <- as.integer(rownames(g))
      E[idx, ] <- E[idx, ] + g
    }
  }
  list(E = E, combos = combos, n_pix = n_pix)
}
bucket_choose <- function(BB, yy, n_pix) {
  rows <- as.vector(outer(seq_len(n_pix), (yy - 1L) * n_pix, "+"))
  B <- rowsum(BB$E[rows, , drop = FALSE], rep(seq_len(n_pix), length(yy)), reorder = TRUE)
  best <- max.col(-B, ties.method = "first")
  data.frame(m = BB$combos$m[best], f = BB$combos$f[best])
}

# ---- pixel climatology: mean observed snow probability per calendar month, from the years in obs other
# than the one predicted, shrunk towards the landscape mean. Returns clim(pix, yi) (yi NA: all years)
make_climatology <- function(obs, n_pix, nY, prior_n = 2) {
  S <- matrix(0, n_pix, 12); N <- S
  k1 <- (obs$month - 1L) * n_pix + obs$pix
  s <- rowsum(obs$y, k1); S[as.integer(rownames(s))] <- s
  s <- rowsum(rep(1, nrow(obs)), k1); N[as.integer(rownames(s))] <- s
  Lm0 <- colSums(S) / pmax(colSums(N), 1); Lm0[colSums(N) == 0] <- mean(obs$y)
  Spy <- matrix(0, n_pix * nY, 12); Npy <- Spy
  k2 <- (obs$month - 1L) * (n_pix * nY) + (obs$pix - 1L) * nY + obs$yi
  s <- rowsum(obs$y, k2); Spy[as.integer(rownames(s))] <- s
  s <- rowsum(rep(1, nrow(obs)), k2); Npy[as.integer(rownames(s))] <- s
  rm(k1, k2, s)
  Lm <- function(n) matrix(Lm0, n, 12, byrow = TRUE)
  function(pix, yi) {
    out <- (S[pix, , drop = FALSE] + prior_n * Lm(length(pix))) / (N[pix, , drop = FALSE] + prior_n)
    has <- !is.na(yi)
    if (any(has)) {
      key <- (pix[has] - 1L) * nY + yi[has]
      out[has, ] <- (S[pix[has], , drop = FALSE] - Spy[key, , drop = FALSE] + prior_n * Lm(sum(has))) /
        (N[pix[has], , drop = FALSE] - Npy[key, , drop = FALSE] + prior_n)
    }
    colnames(out) <- sprintf("clim_%02d", 1:12)
    out
  }
}

static_cols <- c("elev", "slope", "northness", "eastness", "rad_may", "tpi_s", "tpi_l", "scd", "esalc", "x_rel", "y_rel")

# features that do not depend on the fold: weather at the pixel's band, season, static context
feature_base <- function(W, pixels, pix, day) {
  ix <- cbind(day, pixels$band[pix])
  X <- vapply(W$band, function(m) m[ix], numeric(length(pix)))
  if (!is.matrix(X)) X <- matrix(X, nrow = 1, dimnames = list(NULL, names(W$band)))
  cbind(X, as.matrix(W$common[day, , drop = FALSE]), as.matrix(pixels[pix, static_cols, drop = FALSE]))
}

# logit of the daily model curve of one hydrological year [n_pix x 366] (NA on day 366 of short years)
model_curve_year <- function(y, W, pixels, clim, pb, model, start_month, yi, n_rounds) {
  n_pix <- nrow(pixels)
  dd <- seq(hydro_start(y, start_month), hydro_start(y + 1L, start_month) - 1, by = "day")
  nd <- length(dd)
  pix <- rep(seq_len(n_pix), times = nd)
  day <- rep(match(dd, W$dates), each = n_pix)
  X <- cbind(feature_base(W, pixels, pix, day), pix_bucket = pb[cbind(day, pix)], clim(pix, rep(yi, length(pix))))
  p <- if (is.null(n_rounds)) stats::predict(model, X) else stats::predict(model, X, num_iteration = n_rounds)
  E <- matrix(NA_real_, n_pix, 366)
  E[, seq_len(nd)] <- matrix(stats::qlogis(pmin(pmax(p, 1e-4), 1 - 1e-4)), n_pix, nd)
  E
}

# monotone constraints: +1 snow increases with, -1 decreases with, 0 free
monotone_vector <- function(fn) {
  m <- integer(length(fn))
  m[grepl("^snow_m|^bucket|^pix_bucket|^snow_d3", fn)] <- 1L
  m[grepl("^pdd_m|^radpdd_m|^T_d1|^T_m3|^dpdd_m|^Td_d1", fn)] <- -1L
  m
}

# scenes removed by the scene QC of reconstruct_snow()
removed_scenes <- function(ls) {
  f <- rfile(ls, "diagnostics", "scenes_removed.csv", old = "scenes_removed.csv")
  if (!file.exists(f)) return(integer(0))
  x <- read_csv_any(f)
  if (!nrow(x)) integer(0) else unique(as.integer(x$scene))
}

# Weighted Brier score of the predictions p and of the baseline p0, the skill score 1 - B / B0 and the
# accuracy, per group (a named list of grouping vectors)
skill_table <- function(obs, p, p0, by) {
  ok <- !is.na(p) & !is.na(p0)
  d <- data.frame(by, w = obs$w, e = obs$w * (p - obs$y)^2, e0 = obs$w * (p0 - obs$y)^2,
                  hit = obs$w * ((p >= 0.5) == (obs$y >= 0.5)), n = 1)[ok, ]
  a <- stats::aggregate(d[c("w", "e", "e0", "hit", "n")], d[names(by)], sum)
  data.frame(a[names(by)], n = a$n, brier = a$e / a$w, brier_base = a$e0 / a$w, skill = 1 - a$e / a$e0,
             accuracy = a$hit / a$w)
}

# Melt-timing class of the pixels: terciles of snowman's long-term snow-cover duration
melt_timing_class <- function(pixels) {
  q <- stats::quantile(pixels$scd, c(1, 2) / 3, na.rm = TRUE)
  factor(ifelse(pixels$scd <= q[1], "early", ifelse(pixels$scd <= q[2], "intermediate", "late")),
         levels = c("early", "intermediate", "late"))
}
