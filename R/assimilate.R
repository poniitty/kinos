#' Reconstruct snow cover anchored to the observations
#'
#' For every year with observations, smooth corrections at the landscape, cluster and pixel level are
#' added to the model curve of [fit_snow_model()] (on the logit scale), so that the daily snow cover
#' follows the Landsat observations where they exist and the model in between:
#' `eta(i, t) = model(i, t) + L(t) + C(cluster(i), t) + P(i, t)`. Each correction has a Gaussian prior
#' that pulls it to zero and keeps it smooth in time, with a season-dependent time scale (long in
#' spring, short in autumn). Each scene also gets a systematic error term. Observations whose large
#' deviation from the model is not repeated on another date are down-weighted (cloud or haze classified
#' as snow, isolated flips), while real anomalies seen on several dates keep their weight.
#'
#' The pixel-level SD and the time-scale multiplier are chosen by predicting withheld single
#' observations and whole scenes. Melt-out is kept between the last confident snowy and the first
#' confident bare observation of the melt season (if that needs at most `melt_bound_max_shift` days).
#' Scene QC removes single uncorroborated scenes that drive a drastic anomaly year
#' (`results/diagnostics/scenes_removed.csv`).
#'
#' @param ls A landscape after [fit_snow_model()].
#' **Uncertainty** (optional, setting `n_samples`, e.g. 20): the corrections are drawn `n_samples` times
#' from their approximate posterior (Gaussian at the fit, levels drawn independently), the annual
#' metrics are computed for every draw, and their standard deviations are kept (`sdd_sd`, `onset_sd`,
#' `scd_sd`). The cost is roughly `n_samples` times that of the final fit.
#'
#' **Model skill by melt timing** (`results/diagnostics/skill_melt_timing.csv`): per class of early, intermediate and
#' late melting pixels (terciles of the snowman snow-cover duration), the error of the out-of-fold model
#' melt-out against the image-anchored one (mean absolute error, bias), the correlation of the class's
#' yearly mean anomalies between model and reconstruction, and the correlation of the class's yearly
#' anomalies with those of the other classes (do they vary together from year to year?).
#'
#' @return The landscape, invisibly; `results/annual_recon.csv.gz` (melt-out, onset and snow-day sum per pixel
#'   and year with observations; see [read_annual()]), the daily snow probabilities `daily/recon_<year>.rds`
#'   (see [read_daily_snow()]) and the tuning grid `results/diagnostics/assim_tuning.csv`.
#' @export
reconstruct_snow <- function(ls) {
  check_landscape(ls)
  s <- ls$settings; ac <- s$assim; ssn <- season_of(ls)
  set.seed(s$seed)
  pixels <- read_pixels(ls)
  obs <- readRDS(lpath(ls, "obs.rds"))
  rm_sc <- removed_scenes(ls)
  if (length(rm_sc)) obs <- obs[!obs$scene %in% rm_sc, ]
  n_pix <- nrow(pixels)
  years <- sort(unique(obs$hyear))
  years <- years[file.exists(lpath(ls, "curves", sprintf("curve_%d.rds", years)))]
  if (!length(years)) stop("No model curves: run fit_snow_model() first")
  obs <- obs[obs$hyear %in% years, ]
  obs$off <- obs_offset(ls, obs)     # sensor offsets (logit; 0 unless the sensor correction is on)
  curve <- function(y) readRDS(lpath(ls, "curves", sprintf("curve_%d.rds", y))) / 100
  am <- function(P) annual_metrics(P, s$metrics$min_run_days, start_month = ssn$start, seasonal = ssn$regime != "aseasonal")
  msg("%s: anchoring %d years to %d observations", ls$site_name, length(years), nrow(obs))

  # ---- tuning on withheld whole scenes and single pixel-observations
  sc_all <- unique(obs$scene)
  ho_scene <- sc_all[sample.int(length(sc_all), round(ac$holdout_scenes * length(sc_all)))]
  obs$ho <- ifelse(obs$scene %in% ho_scene, "scene", "")
  cand <- which(obs$ho == "")
  obs$ho[cand[sample.int(length(cand), round(ac$holdout_obs * length(cand)))]] <- "pixel"
  obs_y <- split(obs, obs$hyear)
  configs <- if (!is.null(ac$fixed)) data.frame(pixel_sd = ac$fixed[["pixel_sd"]], ell_scale = ac$fixed[["ell_scale"]]) else
    expand.grid(pixel_sd = ac$tune_pixel_sd, ell_scale = ac$tune_ell_scale)
  ac_for <- function(k) { a <- ac; a$sd[["pixel"]] <- configs$pixel_sd[k]; a$ell_scale <- configs$ell_scale[k]; a }
  k_best <- 1L
  cf <- function(y) lpath(ls, "curves", sprintf("curve_%d.rds", y))
  if (nrow(configs) > 1) {
    ty <- if (!is.null(ac$tune_n_years) && length(years) > ac$tune_n_years) sort(years[sample.int(length(years), ac$tune_n_years)]) else years
    msg("Tuning on withheld observations (%d settings, %d years)", nrow(configs), length(ty))
    jobs <- lapply(ty, function(y) list(file = cf(y), ob = obs_y[[as.character(y)]]))
    tun <- do.call(rbind, par_jobs(jobs, assim_score_job, s$threads, cluster = pixels$cluster, configs = configs, ac = ac))
    tun <- stats::aggregate(cbind(w, se) ~ set + k, data = tun, FUN = sum)
    tun$brier <- tun$se / tun$w
    crit <- stats::aggregate(brier ~ k, data = tun, FUN = mean)
    k_best <- crit$k[which.min(crit$brier)]
    tun$pixel_sd <- configs$pixel_sd[tun$k]; tun$ell_scale <- configs$ell_scale[tun$k]
    utils::write.csv(tun, rpath(ls, "diagnostics", "assim_tuning.csv"), row.names = FALSE)
  }
  acb <- ac_for(k_best)
  msg("Pixel SD %.2f, time-scale multiplier %.2f", acb$sd[["pixel"]], acb$ell_scale)
  # at the edge of the grid: warn only if the edge setting is clearly (> 1 %) better than its neighbour inside
  if (nrow(configs) > 1) {
    cb <- crit$brier[match(seq_len(nrow(configs)), crit$k)]
    edge_gain <- function(v, vals, other, other_v) {
      if (length(vals) < 2 || !(v %in% range(vals))) return(0)
      sv <- sort(vals); nb <- if (v == sv[1]) sv[2] else sv[length(sv) - 1]
      k_nb <- which(configs[[other]] == other_v & configs[[if (other == "ell_scale") "pixel_sd" else "ell_scale"]] == nb)
      if (!length(k_nb)) return(0)
      1 - min(crit$brier) / cb[k_nb[1]]
    }
    g <- max(edge_gain(acb$sd[["pixel"]], unique(configs$pixel_sd), "ell_scale", acb$ell_scale),
             edge_gain(acb$ell_scale, unique(configs$ell_scale), "pixel_sd", acb$sd[["pixel"]]))
    if (g > 0.01)
      warning(sprintf("The tuned assimilation setting is at the edge of the grid and %.1f %% better than its neighbour ", 100 * g),
              "(tune_pixel_sd, tune_ell_scale): consider widening it", call. = FALSE)
    else if (g > 0) msg("  (at the edge of the grid, but only %.2f %% better than its neighbour inside: the score has levelled off)", 100 * g)
  }

  # ---- final fit per year with all observations
  mpar <- list(min_run = s$metrics$min_run_days, start_month = ssn$start, seasonal = ssn$regime != "aseasonal")
  final_job <- function(y, drop = integer(0)) {
    ob <- obs_y[[as.character(y)]]
    if (is.null(ob)) ob <- obs[0, ]
    if (length(drop)) ob <- ob[!ob$scene %in% drop, ]
    list(file = cf(y), ob = ob, y = y)
  }
  final_year <- function(y, drop = integer(0))
    assim_final_job(final_job(y, drop), cluster = pixels$cluster, pix = pixels$pix, ac = acb, mpar = mpar)
  msg("Final reconstruction")
  res <- par_jobs(lapply(years, final_job), assim_final_job, s$threads, cluster = pixels$cluster, pix = pixels$pix,
                  ac = acb, mpar = mpar)
  names(res) <- years
  bad <- vapply(res, function(x) inherits(x, "try-error") || is.null(x), logical(1))
  if (any(bad)) stop("Reconstruction failed for years: ", paste(years[bad], collapse = ", "))

  # ---- scene QC
  qc <- s$scene_qc; removed <- NULL; cand_years <- integer(0)
  if (isTRUE(qc$enabled)) {
    dev <- do.call(rbind, lapply(res, function(a) data.frame(hyear = a$hyear[1],
      d_sdd = mean(pmin(a$sdd_raw, 367) - pmin(a$sdd_model, 367), na.rm = TRUE),
      d_scd = mean(a$scd - a$scd_model, na.rm = TRUE))))
    rz <- function(v) (v - stats::median(v, na.rm = TRUE)) / max(1.4826 * stats::mad(v, na.rm = TRUE), 1)
    dev$z <- pmax(abs(rz(dev$d_sdd)), abs(rz(dev$d_scd)), na.rm = TRUE)
    flagged <- dev$z > qc$z & (abs(dev$d_sdd) > qc$min_days | abs(dev$d_scd) > qc$min_days)
    cand_years <- dev$hyear[flagged %in% TRUE]
    check_year <- function(y) {
      E0 <- curve(y); T <- sum(!is.na(E0[1, ]))
      ob <- obs_y[[as.character(y)]]
      if (is.null(ob) || !nrow(ob)) return(NULL)
      a_old <- res[[as.character(y)]]
      year_dev <- function(drop) {
        f <- assimilate_year(E0, ob[!ob$scene %in% drop, ], pixels$cluster, acb)
        P <- matrix(NA_real_, n_pix, 366); P[, seq_len(T)] <- stats::plogis(E0[, seq_len(T)] + f$corr)
        a <- am(P)
        c(mean(pmin(a$sdd, 367) - pmin(a_old$sdd_model, 367), na.rm = TRUE), mean(a$scd - a_old$scd_model, na.rm = TRUE))
      }
      size <- function(d) sum(abs(d), na.rm = TRUE)
      base <- year_dev(integer(0))
      p0 <- stats::plogis(E0[cbind(ob$pix, ob$hday)] + (if (is.null(ob$off)) 0 else ob$off))
      sc <- stats::aggregate(cbind(dw = (ob$y - p0) * ob$w, w = ob$w, dayw = ob$hday * ob$w) ~ scene, FUN = sum, data = ob)
      sc$dev <- sc$dw / sc$w; sc$day <- sc$dayw / sc$w
      sc$corroborated <- vapply(seq_len(nrow(sc)), function(i) {
        nb <- abs(sc$day - sc$day[i]) <= qc$corroborate_days & seq_len(nrow(sc)) != i
        any(sign(sc$dev[nb]) == sign(sc$dev[i]) & abs(sc$dev[nb]) >= 0.5 * abs(sc$dev[i]))
      }, logical(1))
      cand <- sc[abs(sc$dev) >= qc$min_scene_dev & !sc$corroborated, ]
      out <- NULL; drop <- integer(0)
      for (it in seq_len(qc$max_per_year)) {
        cand <- cand[!cand$scene %in% drop, ]
        if (!nrow(cand)) break
        infl <- vapply(cand$scene, function(k) 1 - size(year_dev(c(drop, k))) / max(size(base), 1e-6), 0)
        j <- which.max(infl)
        if (infl[j] < qc$min_influence) break
        drop <- c(drop, cand$scene[j])
        out <- rbind(out, data.frame(hyear = y, scene = cand$scene[j], scene_dev = cand$dev[j], influence = infl[j]))
      }
      out
    }
    if (length(cand_years)) {
      removed <- do.call(rbind, lapply(cand_years, check_year))
      if (!is.null(removed) && nrow(removed)) {
        scenes <- readRDS(lpath(ls, "scenes.rds"))
        removed <- merge(removed, scenes[, c("scene", "file", "date")], by = "scene", all.x = TRUE)
        fr <- rfile(ls, "diagnostics", "scenes_removed.csv", old = "scenes_removed.csv")
        prev <- if (file.exists(fr)) read_csv_any(fr) else NULL
        allr <- rbind(prev[, intersect(names(prev), names(removed)), drop = FALSE], removed)
        # a rerun of the reconstruction finds the same scenes again: keep each scene once (latest row)
        allr <- allr[!duplicated(allr$scene, fromLast = TRUE), , drop = FALSE]
        utils::write.csv(allr, rpath(ls, "diagnostics", "scenes_removed.csv"), row.names = FALSE)
        for (y in unique(removed$hyear)) res[[as.character(y)]] <- final_year(y, drop = removed$scene[removed$hyear == y])
      }
    }
    msg("Scene QC: %d of %d years examined, %d scene(s) removed", length(cand_years), nrow(dev),
        if (is.null(removed)) 0L else nrow(removed))
  }
  annual <- do.call(rbind, res)
  keep <- c("pix", "hyear", "sdd", "onset", "scd", "sdd_model", "scd_model")
  if (isTRUE(acb$n_samples > 0)) keep <- c(keep, "sdd_sd", "onset_sd", "scd_sd")
  write_csv_gz(annual[, keep], rpath(ls, "annual_recon.csv.gz"))
  mt <- melt_timing_skill(annual, read_pixels(ls))
  utils::write.csv(mt, rpath(ls, "diagnostics", "skill_melt_timing.csv"), row.names = FALSE)
  msg("Model melt-out against the reconstruction (out-of-fold), by melt timing: %s",
      paste(sprintf("%s MAE %.1f d, r %.2f", mt$melt_timing, mt$mae_sdd, mt$r_anomaly), collapse = "; "))
  ls <- mark_done(ls, "reconstruction", pixel_sd = acb$sd[["pixel"]], ell_scale = acb$ell_scale,
                  n_removed = if (is.null(removed)) 0L else nrow(removed))
  assess_reliability(ls)
  invisible(ls)
}

# ---- per-year jobs (run on separate R processes; they use only the helpers listed in par_jobs) ------
assim_score_job <- function(job, cluster, configs, ac) {
  ob <- job$ob
  if (is.null(ob)) return(NULL)
  tr <- ob[ob$ho == "", ]; te <- ob[ob$ho != "", ]
  if (!nrow(te)) return(NULL)
  E0 <- readRDS(job$file) / 100
  do.call(rbind, lapply(seq_len(nrow(configs)), function(k) {
    a <- ac; a$sd[["pixel"]] <- configs$pixel_sd[k]; a$ell_scale <- configs$ell_scale[k]
    f <- assimilate_year(E0, tr, cluster, a)
    p <- stats::plogis(E0[cbind(te$pix, te$hday)] + f$corr[cbind(te$pix, te$hday)] + (if (is.null(te$off)) 0 else te$off))
    stats::aggregate(cbind(w, se) ~ set + k, FUN = sum, data = data.frame(set = te$ho, k = k, w = te$w, se = te$w * (p - te$y)^2))
  }))
}
assim_final_job <- function(job, cluster, pix, ac, mpar) {
  E0 <- readRDS(job$file) / 100; T <- sum(!is.na(E0[1, ])); n_pix <- nrow(E0)
  ob <- job$ob
  am <- function(P) annual_metrics(P, mpar$min_run, start_month = mpar$start_month, seasonal = mpar$seasonal)
  f <- assimilate_year(E0, ob, cluster, ac)
  P <- matrix(NA_real_, n_pix, 366); P[, seq_len(T)] <- stats::plogis(E0[, seq_len(T)] + f$corr)
  a <- am(P); a$sdd_raw <- a$sdd
  # the anchored daily probabilities (landscape_snow(), thermal_exposure())
  store_daily(dirname(dirname(job$file)), "recon", job$y, P)
  P0 <- matrix(NA_real_, n_pix, 366); P0[, seq_len(T)] <- stats::plogis(E0[, seq_len(T)])
  a0 <- am(P0); a$sdd_model <- a0$sdd; a$scd_model <- a0$scd
  ob$r <- if (nrow(ob)) f$r else numeric(0)
  mb <- melt_bounds(ob, n_pix, ac$melt_from_day)
  need <- ifelse(!is.na(mb$lo) & !is.na(a$sdd) & a$sdd <= mb$lo, mb$lo + 1 - a$sdd,
                 ifelse(!is.na(mb$hi) & !is.na(a$sdd) & a$sdd > mb$hi, mb$hi - a$sdd, 0))
  ab <- need != 0 & abs(need) <= ac$melt_bound_max_shift
  a$sdd[ab] <- a$sdd[ab] + need[ab]
  a$pix <- pix; a$hyear <- job$y
  a$sdd_sd <- NA_real_; a$onset_sd <- NA_real_; a$scd_sd <- NA_real_
  if (isTRUE(ac$n_samples > 0)) {
    set.seed(job$y)
    S <- lapply(sample_corrections(f, cluster, ac$n_samples), function(cs) {
      Ps <- matrix(NA_real_, n_pix, 366); Ps[, seq_len(T)] <- stats::plogis(E0[, seq_len(T)] + cs)
      am(Ps)
    })
    sdv <- function(v) apply(vapply(S, function(x) if (v == "scd") x[[v]] else pmin(x[[v]], 367), numeric(n_pix)), 1, stats::sd, na.rm = TRUE)
    a$sdd_sd <- sdv("sdd"); a$onset_sd <- sdv("onset"); a$scd_sd <- sdv("scd")
  }
  a[, c("pix", "hyear", "sdd", "onset", "scd", "sdd_raw", "sdd_model", "scd_model", "sdd_sd", "onset_sd", "scd_sd")]
}

# Run fun on each job on `threads` fresh R processes (sequentially for 1). Fresh processes, not forks:
# a session that has just fitted the model holds a large heap, and forked copies of it run out of memory.
par_jobs <- function(jobs, fun, threads = 1, ...) {
  threads <- max(1L, min(as.integer(threads), length(jobs)))
  if (threads == 1) return(lapply(jobs, fun, ...))
  helpers <- c("assimilate_year", "fit_levels", "prior_bands", "prior_times", "tridiag_solve", "tridiag_sample",
               "sample_corrections", "season_ell",
               "group_support", "annual_metrics", "snow_season", "melt_bounds", "%||%", "store_daily", "daily_file")
  ns <- environment(par_jobs)
  env <- new.env(parent = globalenv())
  for (h in helpers) { f <- get(h, envir = ns); environment(f) <- globalenv(); assign(h, f, envir = env) }
  environment(fun) <- globalenv()
  cl <- parallel::makeCluster(threads)
  on.exit(parallel::stopCluster(cl), add = TRUE)
  parallel::clusterExport(cl, helpers, envir = env)
  parallel::parLapplyLB(cl, jobs, fun, ...)
}

# ---- time-varying hierarchical corrections ---------------------------------------------------------------
# precision of the prior as vectors: lam0 (pull to 0), lamd (smoothness between t and t + 1)
prior_bands <- function(ell, sigma) {
  T <- length(ell)
  list(lam0 = 1 / (2 * ell * sigma^2), lamd = ((ell[-1] + ell[-T]) / 2) / (2 * sigma^2))
}
prior_times <- function(X, pb) {
  T <- ncol(X)
  out <- sweep(X, 2, pb$lam0, `*`)
  LD <- sweep(X[, -1, drop = FALSE] - X[, -T, drop = FALSE], 2, pb$lamd, `*`)
  out[, -T] <- out[, -T, drop = FALSE] - LD
  out[, -1] <- out[, -1, drop = FALSE] + LD
  out
}
# solve (diag(H) + Q) X = R for each row (vectorised Thomas algorithm)
tridiag_solve <- function(H, R, pb) {
  n <- nrow(H); T <- ncol(H)
  ll <- c(0, pb$lamd); lr <- c(pb$lamd, 0)
  cp <- matrix(0, n, T); dp <- matrix(0, n, T)
  b <- H[, 1] + pb$lam0[1] + lr[1]
  cp[, 1] <- -lr[1] / b; dp[, 1] <- R[, 1] / b
  for (t in 2:T) {
    a <- -ll[t]
    b <- H[, t] + pb$lam0[t] + ll[t] + lr[t] - a * cp[, t - 1]
    cp[, t] <- if (t < T) -lr[t] / b else 0
    dp[, t] <- (R[, t] - a * dp[, t - 1]) / b
  }
  X <- matrix(0, n, T); X[, T] <- dp[, T]
  for (t in (T - 1):1) X[, t] <- dp[, t] - cp[, t] * X[, t + 1]
  X
}
season_ell <- function(knots, values, scale = 1, T = 366) stats::approx(knots, values, xout = seq_len(T), rule = 2)$y * scale

fit_levels <- function(E0, ob, cluster, pb, levels, wobs, n_iter, sd_scene) {
  n_pix <- nrow(E0); T <- ncol(E0); K <- max(cluster)
  X <- list(L = matrix(0, 1, T), C = matrix(0, K, T), P = matrix(0, n_pix, T))
  Hs <- list(L = matrix(0, 1, T), C = matrix(0, K, T), P = matrix(0, n_pix, T))
  sc <- factor(ob$scene); s <- numeric(nlevels(sc)); sci <- as.integer(sc)
  unit <- list(L = rep(1L, nrow(ob)), C = cluster[ob$pix], P = ob$pix)
  nun <- c(L = 1L, C = K, P = n_pix)
  off <- if (is.null(ob$off)) 0 else ob$off      # sensor offsets of the observations (logit)
  eta_obs <- function() E0[cbind(ob$pix, ob$hday)] + off + X$L[1, ob$hday] + X$C[cbind(unit$C, ob$hday)] +
    X$P[cbind(ob$pix, ob$hday)] + s[sci]
  if (nrow(ob)) for (it in seq_len(n_iter)) {
    for (lv in levels) {
      p <- stats::plogis(eta_obs())
      key <- (ob$hday - 1L) * nun[[lv]] + unit[[lv]]
      g <- rowsum(wobs * (ob$y - p), key); h <- rowsum(wobs * p * (1 - p), key)
      G <- matrix(0, nun[[lv]], T); H <- G
      G[as.integer(rownames(g))] <- g; H[as.integer(rownames(h))] <- h
      Hs[[lv]] <- H
      rows <- if (lv == "P") which(rowSums(H) > 0) else seq_len(nun[[lv]])
      if (!length(rows)) next
      Rhs <- G[rows, , drop = FALSE] - prior_times(X[[lv]][rows, , drop = FALSE], pb[[lv]])
      D <- tridiag_solve(H[rows, , drop = FALSE], Rhs, pb[[lv]])
      X[[lv]][rows, ] <- X[[lv]][rows, , drop = FALSE] + pmax(pmin(D, 3), -3)
    }
    p <- stats::plogis(eta_obs())
    g <- rowsum(wobs * (ob$y - p), sci)[, 1]; h <- rowsum(wobs * p * (1 - p), sci)[, 1]
    s <- s + (g - s / sd_scene^2) / (h + 1 / sd_scene^2)
  }
  list(X = X, s = stats::setNames(s, levels(sc)), Hs = Hs)
}

# Draw from N(0, (diag(H) + Q)^-1) for each row: Cholesky of the tridiagonal precision
tridiag_sample <- function(H, pb) {
  n <- nrow(H); T <- ncol(H)
  ll <- c(0, pb$lamd); lr <- c(pb$lamd, 0)
  l <- matrix(0, n, T); m <- matrix(0, n, T)
  l[, 1] <- sqrt(H[, 1] + pb$lam0[1] + lr[1])
  for (t in 2:T) {
    m[, t] <- -ll[t] / l[, t - 1]
    l[, t] <- sqrt(pmax(H[, t] + pb$lam0[t] + ll[t] + lr[t] - m[, t]^2, 1e-12))
  }
  z <- matrix(stats::rnorm(n * T), n, T)
  X <- matrix(0, n, T); X[, T] <- z[, T] / l[, T]
  for (t in (T - 1):1) X[, t] <- (z[, t] - m[, t + 1] * X[, t + 1]) / l[, t]
  X
}

# mean residual of each observation's group in other scenes within +-window days
group_support <- function(res, w, group, hday, scene, window) {
  own_key <- paste(group, scene)
  agg <- stats::aggregate(cbind(rw = res * w, w = w, hday = hday * w) ~ group + scene, FUN = sum,
                          data = data.frame(res, w, group, scene, hday))
  agg$day <- agg$hday / agg$w
  sup <- rep(NA_real_, nrow(agg))
  for (g in unique(agg$group)) {
    k <- which(agg$group == g)
    if (length(k) < 2) next
    d <- abs(outer(agg$day[k], agg$day[k], "-"))
    win <- window[pmin(pmax(round(agg$day[k]), 1), length(window))]
    nb <- d <= win & d > 0
    sw <- nb %*% agg$w[k]; srw <- nb %*% agg$rw[k]
    sup[k] <- ifelse(sw > 0, srw / sw, NA)
  }
  sup[match(own_key, paste(agg$group, agg$scene))]
}

assimilate_year <- function(E0, ob, cluster, ac) {
  n_pix <- nrow(E0); T <- sum(!is.na(E0[1, ])); E0 <- E0[, seq_len(T), drop = FALSE]
  rb <- ac$robust
  ell <- season_ell(ac$ell_knots, ac$ell_values, ac$ell_scale %||% 1, T)
  mult <- rep(1, nrow(ob))
  if (nrow(ob)) {
    window <- pmax(ell, rb$support_min_days)
    res <- ob$y - stats::plogis(E0[cbind(ob$pix, ob$hday)] + (if (is.null(ob$off)) 0 else ob$off))
    ps <- group_support(res, ob$w, ob$pix, ob$hday, ob$scene, window)
    cs <- group_support(res, ob$w, cluster[ob$pix], ob$hday, ob$scene, window)
    agrees <- function(sup) !is.na(sup) & sign(sup) == sign(res) & abs(sup) >= rb$support_ratio * abs(res)
    big <- abs(res) > rb$dev_thresh
    none <- is.na(ps) & is.na(cs)
    mult[big & !none & !agrees(ps) & !agrees(cs)] <- rb$unsupported_weight
    mult[big & none] <- rb$isolated_weight
  }
  pb <- list(L = prior_bands(ell, ac$sd[["landscape"]]), C = prior_bands(ell, ac$sd[["cluster"]]),
             P = prior_bands(ell, ac$sd[["pixel"]]))
  fb <- fit_levels(E0, ob, cluster, pb, c("L", "C", "P"), ob$w * mult, ac$n_iter, ac$sd_scene)
  X <- fb$X
  corr <- X$P + X$C[cluster, , drop = FALSE] + matrix(X$L[1, ], n_pix, T, byrow = TRUE)
  list(corr = corr, L = X$L[1, ], C = X$C, scene = fb$s, r = mult, T = T, Hs = fb$Hs, pb = pb)
}

# n_samples draws of the corrections from their approximate posterior (Gaussian at the fit)
sample_corrections <- function(f, cluster, n_samples) {
  n_pix <- length(cluster)
  lapply(seq_len(n_samples), function(k)
    f$corr + tridiag_sample(f$Hs$P, f$pb$P) + tridiag_sample(f$Hs$C, f$pb$C)[cluster, , drop = FALSE] +
      matrix(tridiag_sample(f$Hs$L, f$pb$L)[1, ], n_pix, f$T, byrow = TRUE))
}

# melt-out bracket from confident melt-season observations: the split of the pixel's dated snowy/bare
# observations into "snow before, bare after" with the fewest contradictions
melt_bounds <- function(ob, n_pix, from_day = 182, conf = 0.8) {
  lo <- rep(NA_real_, n_pix); hi <- rep(NA_real_, n_pix)
  ok <- ob$hday >= from_day & ob$r >= 0.5 & (ob$y >= conf | ob$y <= 1 - conf)
  if (!any(ok)) return(data.frame(lo = lo, hi = hi))
  e <- ob[ok, c("pix", "hday", "y")]
  e <- e[order(e$pix, e$hday), ]
  for (sp in split(e, e$pix)) {
    sn <- sp$y >= conf; n <- length(sn)
    if (!any(sn) || all(sn)) next
    k <- seq_len(n - 1)
    cost <- cumsum(!sn)[k] + (sum(sn) - cumsum(sn)[k])
    best <- k[cost == min(cost)]
    lo[sp$pix[1]] <- sp$hday[best[1]]; hi[sp$pix[1]] <- sp$hday[best[length(best)] + 1]
  }
  data.frame(lo = lo, hi = hi)
}

# out-of-fold model melt-out against the reconstruction, per melt-timing class of the pixels
melt_timing_skill <- function(annual, pixels) {
  cl <- melt_timing_class(pixels)[match(annual$pix, pixels$pix)]
  a <- annual[annual$sdd < 367 & annual$sdd_model < 367, ]
  cl <- cl[annual$sdd < 367 & annual$sdd_model < 367]
  # yearly class means and their anomalies
  ym <- function(v) tapply(a[[v]], list(a$hyear, cl), mean)
  R <- ym("sdd"); Mo <- ym("sdd_model")
  an <- function(X) sweep(X, 2, colMeans(X, na.rm = TRUE))
  Ra <- an(R); Ma <- an(Mo)
  cc <- suppressWarnings(stats::cor(Ra, use = "pairwise.complete.obs"))
  do.call(rbind, lapply(levels(cl), function(k) {
    i <- which(cl == k); e <- a$sdd_model[i] - a$sdd[i]
    others <- setdiff(levels(cl), k)
    data.frame(melt_timing = k, n_pixel_years = length(i), mean_sdd = mean(a$sdd[i]),
               mae_sdd = mean(abs(e)), bias_sdd = mean(e),
               r_anomaly = suppressWarnings(stats::cor(Ra[, k], Ma[, k], use = "complete.obs")),
               sd_year_anomaly = stats::sd(Ra[, k], na.rm = TRUE),
               r_with_early = if (k == "early") NA else cc[k, "early"],
               r_with_intermediate = if (k == "intermediate") NA else cc[k, "intermediate"],
               r_with_late = if (k == "late") NA else cc[k, "late"])
  }))
}
