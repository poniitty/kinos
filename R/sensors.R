#' Sensor differences in the snow observations (experimental)
#'
#' Landsat TM and ETM+ see the landscape more blurred than OLI, and their snowman classifications can
#' also differ in level. Because the record moves from TM/ETM+ to OLI, such differences can look like a
#' trend. This function estimates, per sensor group and relative to Landsat 8 OLI, two effects on the
#' logit scale of the snow labels:
#' * `level`: a shift of all labels;
#' * `edge`: a shift proportional to the pixel's local excess of snow-cover duration over its eight
#'   neighbours (snowman `scd`, per 10 days). A blurred sensor sees less snow on a late-lying patch
#'   (positive excess) and more around it (negative excess), so its `edge` effect is negative.
#'
#' **Only years in which both sensors imaged the landscape are used**, so the estimates compare the
#' sensors under the same weather and cannot absorb a climate trend. Each scene's observations in the
#' snow transition (model probability 0.1-0.9) are first compared with the out-of-fold daily model of
#' [fit_snow_model()] (so the day-to-day weather is accounted for): a level and an edge slope per scene.
#' The sensors are then compared on these scene values by a robust (Huber) regression with year effects.
#' The scene is the unit: its observations share the atmosphere and classification errors of that day,
#' and a few odd scenes do not drive the result.
#'
#' Sensor groups and the years each is compared in (setting `model$sensor_pairs`): `OLI2` (Landsat 9)
#' against `OLI` in 2022-; `ETM` (ETM+) against `OLI` in 2013-2022; `TM` against `ETM` in 1999-2011,
#' chained to `OLI` through `ETM`. (ETM+ before and after its orbit drift of 2017 did not differ
#' significantly in the test landscapes, so they are one group.)
#'
#' Robustness: the standard errors are first calibrated with placebo comparisons (OLI scenes of the
#' same years split at random into two groups, 50 times: where their t values spread more than they
#' should, all standard errors are inflated by that factor). An effect is then applied only where the
#' data show it; each estimate `b` with standard error `s` is shrunk to `b * max(0, 1 - (2 s / b)^2)`, which is 0 for |t| < 2 and close to `b` for clear
#' effects. Where a pair has fewer than `sensor_min_scenes` usable scenes of either sensor (scenes with at
#' least `sensor_min_scene_obs` transition observations), its effects are 0.
#'
#' With the setting `model$sensor_correction = TRUE`, [fit_snow_model()] and [reconstruct_snow()] then
#' treat these effects as known offsets of each observation: the daily model and the reconstruction
#' describe the snow as Landsat 8 OLI would see it, and an ETM+ or TM observation is compared with that
#' plus its sensor's offset. Run order: [fit_snow_model()], `sensor_effects()`, [fit_snow_model()]
#' again, [reconstruct_snow()] ([run_kinos()] does this by itself when the setting is on).
#'
#' **What the sensors can do to the trends.** After [reconstruct_snow()], the function also turns the level
#' differences (unshrunk, with their standard errors) into days of melt-out and snow cover, through the
#' slope of the model's logit at melt-out and onset, and into a trend, through the change of each sensor's
#' share of the observations over the years (`sensor_part`). Beside it stand the trends of the
#' reconstruction and of the out-of-fold model over the same years and the trend of their difference. No
#' sensor enters the model's weather, so a clear difference is either a sensor effect or a change that the
#' weather does not explain; compare it with `sensor_part`. At three test landscapes the sensors could add
#' -0.2 (SE 0.4), +0.1 (0.2) and -0.1 (1.4) days per decade to melt-out trends of -2.2, -5.2 and +1.9.
#'
#' @param ls A landscape after [fit_snow_model()].
#' @return The landscape, invisibly; `results/diagnostics/sensor_effects.csv` (per sensor group: raw
#'   and shrunk `level` and `edge` with standard errors, chained to OLI, and the scenes used),
#'   `results/diagnostics/sensor_scene_effects.csv` (the level and edge slope of every scene) and, after
#'   [reconstruct_snow()], `results/diagnostics/sensor_trends.csv` (days per decade, for melt-out and snow
#'   days: trends of the reconstruction, of the model and of their difference, and the sensors' part).
#' @export
sensor_effects <- function(ls) {
  check_landscape(ls)
  sm <- utils::modifyList(kinos_defaults()$model, ls$settings$model)
  obs <- readRDS(lpath(ls, "obs.rds")); sc <- readRDS(lpath(ls, "scenes.rds"))
  obs$grp <- sensor_group(sc$file[obs$scene], obs$hyear)
  obs$exz <- local_excess(ls)[obs$pix] / 10
  obs$p <- oof_probability(ls, obs)
  d <- obs[!is.na(obs$p) & obs$p > 0.1 & obs$p < 0.9, ]
  S <- scene_effects(d, sm$sensor_min_scene_obs)
  if (is.null(S)) {
    msg("%s: no scene with at least %d observations in the snow transition: sensors not compared", ls$site_name, sm$sensor_min_scene_obs)
    return(invisible(ls))
  }
  pairs <- sm$sensor_pairs
  E <- do.call(rbind, lapply(names(pairs), function(nm) {
    pr <- pairs[[nm]]
    ss <- S[S$grp %in% c(nm, pr$ref) & S$hyear >= pr$years[1] & S$hyear <= pr$years[2], ]
    compare_scenes(ss, nm, pr$ref, pr$years, sm$sensor_min_scenes)
  }))
  rownames(E) <- NULL
  # calibrate the standard errors with placebo comparisons: OLI scenes split at random into two groups
  # many times; the spread of their t values should be 1, and where it is larger (scenes of a year are
  # alike, a few odd scenes) the standard errors are inflated by that factor
  infl <- placebo_inflation(S, sm$sensor_pairs$ETM$years, ls$settings$seed %||% 1L)
  E$level_se <- E$level_se * infl[["level"]]; E$edge_se <- E$edge_se * infl[["edge"]]
  E$se_inflation_level <- infl[["level"]]; E$se_inflation_edge <- infl[["edge"]]
  msg("  placebo calibration of the standard errors: level x %.2f, edge x %.2f", infl[["level"]], infl[["edge"]])
  shrink <- function(b, s) ifelse(is.na(s) | b == 0, 0, b * pmax(0, 1 - (2 * s / b)^2))
  E$level <- shrink(E$level_raw, E$level_se); E$edge <- shrink(E$edge_raw, E$edge_se)
  # chain to OLI: a group compared with another non-OLI group adds that group's effects
  for (k in seq_len(nrow(E))) {
    r <- E$ref[k]; guard <- 0
    while (r != "OLI" && r %in% E$group && guard < 5) {
      E$level[k] <- E$level[k] + E$level[E$group == r]; E$edge[k] <- E$edge[k] + E$edge[E$group == r]
      r <- E$ref[E$group == r]; guard <- guard + 1
    }
  }
  utils::write.csv(E, rpath(ls, "diagnostics", "sensor_effects.csv"), row.names = FALSE)
  utils::write.csv(S, rpath(ls, "diagnostics", "sensor_scene_effects.csv"), row.names = FALSE)
  for (k in seq_len(nrow(E)))
    msg("  %s vs %s (%s; %d / %d scenes): level %+.2f (SE %s) -> %+.2f, edge %+.2f per 10 d (SE %s) -> %+.2f (logit, chained to OLI)",
        E$group[k], E$ref[k], E$years[k], E$n_scenes[k], E$n_ref[k], E$level_raw[k], format(round(E$level_se[k], 2)),
        E$level[k], E$edge_raw[k], format(round(E$edge_se[k], 2)), E$edge[k])
  tr <- sensor_trends(ls, E, obs)
  if (!is.null(tr)) {
    utils::write.csv(tr, rpath(ls, "diagnostics", "sensor_trends.csv"), row.names = FALSE)
    for (k in seq_len(nrow(tr)))
      msg("  %s %d-%d: trend of the images %+.1f, of the weather model %+.1f, difference %+.2f (SE %.2f) d/decade; sensor differences may add %+.2f (SE %s)",
          if (tr$metric[k] == "sdd") "melt-out" else "snow days", tr$first[k], tr$last[k], tr$recon_trend[k], tr$model_trend[k],
          tr$difference[k], tr$difference_se[k], tr$sensor_part[k], format(round(tr$sensor_part_se[k], 2)))
  }
  invisible(mark_done(ls, "sensor_effects", groups = E$group))
}

# What the sensor differences can do to the trends of the reconstruction. A sensor whose labels show more
# snow than OLI's (level b > 0, logit) puts melt-out b / slope days later and onset b / slope days earlier,
# with the slope of the model's logit per day at melt-out and onset; as the sensors' shares of the
# transition observations change over the years, this becomes a trend (h: change of a sensor's share per
# decade). The raw levels are used (chained to OLI; minus what the sensor correction already takes out), so that a
# difference too uncertain to be corrected still shows in the standard error. Beside it: the trends of the
# reconstruction and of the out-of-fold model over the same years. The model has no sensor in it, so a
# difference between the two is either a sensor effect or a change that the weather does not explain.
sensor_trends <- function(ls, E, obs) {
  fr <- rfile(ls, "annual_recon.csv.gz")
  if (!file.exists(fr) || season_of(ls)$regime == "aseasonal") return(NULL)
  px <- read_pixels(ls); w <- design_weights(px)
  an <- read_csv_any(fr); an$w <- w[match(an$pix, px$pix)]
  yrs <- sort(unique(an$hyear))
  # slope of the model's logit (per day) at melt-out and onset
  sl <- do.call(rbind, lapply(yrs[unique(round(seq(1, length(yrs), length.out = 8)))], function(y) {
    E0 <- readRDS(lpath(ls, "curves", sprintf("curve_%d.rds", y))) / 100
    E0 <- E0[unique(round(seq(1, nrow(E0), length.out = min(400, nrow(E0))))), , drop = FALSE]
    m <- annual_metrics(stats::plogis(E0), ls$settings$metrics$min_run_days, start_month = season_of(ls)$start)
    at <- function(day, sgn) vapply(seq_len(nrow(E0)), function(i) {
      k <- day[i]; if (!is.finite(k) || k < 6 || k > ncol(E0) - 5) return(NA_real_)
      sgn * (E0[i, k + 5] - E0[i, k - 5]) / 10
    }, 0)
    cbind(melt = at(m$sdd, -1), onset = at(m$onset, 1))
  }))
  sl <- pmax(apply(sl, 2, stats::median, na.rm = TRUE), 0.05)
  # yearly shares of the sensors among the observations in the spring and autumn transition
  o <- obs[!is.na(obs$p) & obs$p > 0.1 & obs$p < 0.9, ]
  dec <- (yrs - mean(yrs)) / 10
  h <- function(k) vapply(E$group, function(g) {
    s <- tapply(o$w[k] * (o$grp[k] == g), factor(o$hyear[k], yrs), sum) / tapply(o$w[k], factor(o$hyear[k], yrs), sum)
    ok <- is.finite(s); if (sum(ok) < 8) return(NA_real_)
    stats::coef(stats::lm(as.numeric(s)[ok] ~ dec[ok]))[[2]]
  }, 0)
  hm <- h(o$hday > 182); ho <- h(o$hday <= 182)
  # each estimated difference (group against its reference) enters the group itself and all groups chained to it
  own <- function(g) { r <- g; repeat { ref <- E$ref[E$group == r[length(r)]]; if (!length(ref) || !(ref %in% E$group)) break; r <- c(r, ref) }; r }
  chain <- vapply(E$group, function(d) as.numeric(vapply(E$group, function(g) d %in% own(g), TRUE)), numeric(nrow(E)))   # group x difference
  applied <- if (isTRUE(utils::modifyList(kinos_defaults()$model, ls$settings$model)$sensor_correction)) E$level else 0
  part <- function(H) {                               # H: d(trend) / d(level) per group, days per decade per logit
    if (all(is.na(H))) return(c(NA_real_, NA_real_))
    H[is.na(H)] <- 0
    c(sum(H * (drop(chain %*% E$level_raw) - applied)),
      sqrt(sum((drop(H %*% chain) * E$level_se)^2, na.rm = !anyNA(E$level_se[drop(H %*% chain) != 0]))))
  }
  series <- function(v, vm) {
    k <- is.finite(an[[v]]) & is.finite(an[[vm]]) & (v == "scd" | (an[[v]] < 367 & an[[vm]] < 367))
    f <- function(x) as.numeric((tapply(x[k] * an$w[k], factor(an$hyear[k], yrs), sum) / tapply(an$w[k], factor(an$hyear[k], yrs), sum)))
    r <- f(an[[v]]); m <- f(an[[vm]])
    a <- trend_dec(r, yrs); b <- trend_dec(m, yrs); d <- trend_dec(r - m, yrs)
    data.frame(recon_trend = a[["trend"]], recon_se = a[["se"]], model_trend = b[["trend"]], model_se = b[["se"]],
               difference = d[["trend"]], difference_se = d[["se"]])
  }
  pm <- part(hm / sl[["melt"]]); ps <- part(hm / sl[["melt"]] + ho / sl[["onset"]])
  rbind(data.frame(metric = "sdd", first = min(yrs), last = max(yrs), series("sdd", "sdd_model"), sensor_part = pm[1], sensor_part_se = pm[2]),
        data.frame(metric = "scd", first = min(yrs), last = max(yrs), series("scd", "scd_model"), sensor_part = ps[1], sensor_part_se = ps[2]))
}

# Per scene: level and edge slope of its transition observations against the model (quasi-binomial,
# offset = model logit). Observations of one scene share its atmosphere and classification errors, so
# the scene, not the observation, is the unit that sensor differences are judged on.
scene_effects <- function(d, min_obs = 30) {
  d$eta <- stats::qlogis(pmin(pmax(d$p, 1e-4), 1 - 1e-4)); d$y <- pmin(pmax(d$y, 0), 1)
  out <- lapply(split(d, d$scene), function(g) {
    if (nrow(g) < min_obs) return(NULL)
    ed <- stats::sd(g$exz) >= 0.05        # smooth snow patterns: no late or early patches to compare, level only
    f <- tryCatch(suppressWarnings(stats::glm(if (ed) y ~ exz else y ~ 1, family = stats::quasibinomial(), offset = eta, weights = w, data = g)),
                  error = function(e) NULL)
    if (is.null(f) || !f$converged) return(NULL)
    data.frame(scene = g$scene[1], grp = g$grp[1], hyear = g$hyear[1], n = nrow(g), a = stats::coef(f)[[1]],
               g = if (ed) stats::coef(f)[[2]] else NA_real_)
  })
  do.call(rbind, out)
}

# Spread of the t values of random splits of the OLI scenes (in the given years) into two groups:
# the factor by which the regression's standard errors understate the real uncertainty (at least 1)
placebo_inflation <- function(S, years, seed, n = 50) {
  so <- S[S$grp == "OLI" & S$hyear >= years[1] & S$hyear <= years[2], ]
  if (nrow(so) < 20) return(c(level = 1, edge = 1))
  old <- if (exists(".Random.seed", envir = globalenv())) get(".Random.seed", envir = globalenv()) else NULL
  on.exit(if (!is.null(old)) assign(".Random.seed", old, envir = globalenv()), add = TRUE)
  set.seed(seed)
  tt <- t(replicate(n, {
    x <- so; x$grp <- ifelse(seq_len(nrow(x)) %in% sample(nrow(x), nrow(x) %/% 2), "FAKE", "OLI")
    r <- compare_scenes(x, "FAKE", "OLI", years, 4); c(r$level_raw / r$level_se, r$edge_raw / r$edge_se)
  }))
  c(level = max(1, stats::sd(tt[, 1], na.rm = TRUE)), edge = max(1, stats::sd(tt[, 2], na.rm = TRUE)))
}

# Sensor difference of the scene levels and edge slopes in the overlap years: robust (Huber) regression
# with year effects, scenes weighted by the square root of their observation count
compare_scenes <- function(ss, nm, ref, years, min_scenes = 8) {
  both <- intersect(ss$hyear[ss$grp == nm], ss$hyear[ss$grp == ref])   # years in which both sensors have scenes
  ss <- ss[ss$hyear %in% both, , drop = FALSE]
  n <- c(sum(ss$grp == nm), sum(ss$grp == ref))
  row <- data.frame(group = nm, ref = ref, years = paste(years, collapse = "-"), n_scenes = n[1], n_ref = n[2],
                    level_raw = 0, level_se = NA_real_, edge_raw = 0, edge_se = NA_real_)
  if (min(n) < min_scenes) return(row)
  ss$s <- as.numeric(ss$grp == nm)
  fm <- if (length(unique(ss$hyear)) > 1) . ~ factor(hyear) + s else . ~ s
  fit1 <- function(v) {
    f <- tryCatch(MASS::rlm(stats::update(stats::as.formula(paste(v, "~ 1")), fm), data = ss, weights = sqrt(ss$n), psi = MASS::psi.huber, maxit = 50),
                  error = function(e) NULL)
    if (is.null(f)) return(c(0, NA_real_))
    cf <- summary(f)$coefficients; cf["s", 1:2]
  }
  a <- fit1("a"); g <- fit1("g")
  row$level_raw <- a[[1]]; row$level_se <- a[[2]]; row$edge_raw <- g[[1]]; row$edge_se <- g[[2]]
  row
}

# Sensor group of each observation: TM (Landsat 4-5), ETM (Landsat 7), OLI (Landsat 8), OLI2 (Landsat 9)
sensor_group <- function(file, hyear = NULL) {
  s <- substr(basename(file), 1, 4)
  ifelse(s %in% c("LT04", "LT05"), "TM", ifelse(s == "LE07", "ETM",
         ifelse(s == "LC09", "OLI2", ifelse(s == "LC08", "OLI", "other"))))
}

# Local excess of the snowman snow-cover duration of each sampled pixel over the mean of its 8 neighbours (days)
local_excess <- function(ls) {
  px <- read_pixels(ls)
  scd <- terra::rast(ls$snow_vars)$scd
  ex <- scd - terra::focal(scd, w = matrix(c(1, 1, 1, 1, 0, 1, 1, 1, 1) / 8, 3), fun = "sum", na.rm = FALSE)
  v <- terra::values(ex, mat = FALSE)[px$cell]
  v[is.na(v)] <- 0
  q <- stats::quantile(v, c(0.01, 0.99))
  pmin(pmax(v, q[1]), q[2])     # a few extreme cells (edges of water, glaciers) do not drive the fit
}

# Out-of-fold model probability at each observation (from the saved yearly curves)
oof_probability <- function(ls, obs) {
  p <- rep(NA_real_, nrow(obs))
  for (y in unique(obs$hyear)) {
    f <- lpath(ls, "curves", sprintf("curve_%d.rds", y))
    if (!file.exists(f)) next
    E <- readRDS(f) / 100; ii <- which(obs$hyear == y)
    p[ii] <- stats::plogis(E[cbind(obs$pix[ii], pmin(obs$hday[ii], ncol(E)))])
  }
  p
}

# Logit offset of every observation from its sensor (0 when the correction is off or not estimated)
obs_offset <- function(ls, obs) {
  sm <- utils::modifyList(kinos_defaults()$model, ls$settings$model)
  f <- rfile(ls, "diagnostics", "sensor_effects.csv", old = file.path("model", "sensor_effects.csv"))
  if (!isTRUE(sm$sensor_correction) || !nrow(obs)) return(rep(0, nrow(obs)))
  if (!file.exists(f)) stop("sensor_correction = TRUE, but no results/diagnostics/sensor_effects.csv: run sensor_effects() after a first fit_snow_model()")
  E <- read_csv_any(f)
  sc <- readRDS(lpath(ls, "scenes.rds"))
  g <- sensor_group(sc$file[obs$scene], obs$hyear)
  ex <- local_excess(ls)[obs$pix] / 10
  m <- match(g, E$group)
  off <- ifelse(is.na(m), 0, E$level[m] + E$edge[m] * ex)
  off[is.na(off)] <- 0
  off
}
