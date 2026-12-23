#' How many images a year needs: an image-thinning test
#'
#' Reconstructs the best-observed years again from only `k` randomly chosen images of the year and
#' compares the result with the reconstruction from all of the year's images. `k = 0` is the
#' out-of-fold daily model alone. The error of the landscape's yearly mean (snow days, and melt-out and
#' onset where the snow has a season) is given in days and as a share of the year-to-year variation of
#' the reconstruction, so sites can be compared: where the model is good, even no or few images give
#' the year's value closely; where it is not, the curve shows how many images a year needs.
#'
#' The test is indicative and made to be quick: it uses a random subset of the pixels (`n_pixels`; the
#' reconstruction of the subset is a reconstruction of its own, so its values differ a little from the
#' landscape's), the `n_years` years with the most images and `n_draws` random draws per number of
#' images. The draws run in parallel (forked R processes where the system allows it, `threads` of the
#' settings). The images of a year count as in [assess_reliability()]: scenes with observations at the
#' pixels.
#'
#' @param ls A landscape after [reconstruct_snow()] (needs the model curves of the image years, which
#'   [clean_kinos()] removes).
#' @param k Numbers of images to keep per year (those that the years have).
#' @param n_years Number of best-observed years to thin.
#' @param n_draws Random draws per year and number of images.
#' @param n_pixels Pixels used (random subset).
#' @param plot Write a figure.
#' @param seed Random seed.
#' @return A list (`summary`, `draws`, `years`), invisibly. In `results/diagnostics/`:
#'   `image_sensitivity.csv` (per number of images: mean error of the landscape's snow days, melt-out
#'   and onset in days and relative to the year-to-year SD of the reconstruction's landscape means,
#'   pixel-level mean absolute errors, a non-increasing fit through them (`_smooth`), and
#'   `images_needed_scd`, the images a year needs for its snow days to be within 0.3 of that SD),
#'   `image_sensitivity_draws.csv` (per year, number of images and draw), `image_sensitivity_years.csv`
#'   (each image year with its number of images and the snow-day error expected from the curve) and
#'   `image_sensitivity.png`.
#' @examples
#' \dontrun{
#' s <- image_sensitivity(ls)
#' s$summary
#' }
#' @export
image_sensitivity <- function(ls, k = c(1, 2, 4, 8, 16), n_years = 5, n_draws = 3, n_pixels = 400,
                              plot = TRUE, seed = 1) {
  check_landscape(ls)
  t_start <- Sys.time()
  s <- ls$settings; ssn <- season_of(ls)
  ac <- utils::modifyList(kinos_defaults()$assim, s$assim %||% list())
  st <- ls$steps$reconstruction
  if (!is.null(st$pixel_sd)) ac$sd[["pixel"]] <- st$pixel_sd
  if (!is.null(st$ell_scale)) ac$ell_scale <- st$ell_scale
  pixels <- read_pixels(ls)
  obs <- readRDS(lpath(ls, "obs.rds"))
  rm_sc <- removed_scenes(ls); if (length(rm_sc)) obs <- obs[!obs$scene %in% rm_sc, ]
  obs$off <- tryCatch(obs_offset(ls, obs), error = function(e) 0)
  cf <- function(y) lpath(ls, "curves", sprintf("curve_%d.rds", y))
  nsc <- tapply(obs$scene, obs$hyear, function(x) length(unique(x)))
  yrs_all <- as.integer(names(nsc)); have <- file.exists(cf(yrs_all))
  if (!any(have)) stop("No model curves of the image years: run fit_snow_model() (clean_kinos() removes them)")
  ty <- yrs_all[have][order(-nsc[have])][seq_len(min(n_years, sum(have)))]
  set.seed(seed)
  sub <- sort(sample(nrow(pixels), min(nrow(pixels), n_pixels)))
  cl <- pixels$cluster[sub]
  ob_all <- obs[obs$pix %in% sub & obs$hyear %in% ty, ]
  ob_all$pix <- match(ob_all$pix, sub)
  seasonal <- ssn$regime != "aseasonal"
  am <- function(P) {
    a <- annual_metrics(P, s$metrics$min_run_days, start_month = ssn$start, seasonal = seasonal)
    data.frame(scd = a$scd, sdd = if (seasonal) pmin(a$sdd, 367) else NA_real_,
               onset = if (seasonal) a$onset else NA_real_)
  }
  # one reconstruction of a year's pixel subset from the observations given (NULL: the model alone)
  recon_metrics <- function(E0, o) {
    T <- sum(!is.na(E0[1, ])); P <- matrix(NA_real_, nrow(E0), 366)
    corr <- if (is.null(o)) 0 else assimilate_year(E0, o, cl, ac)$corr
    P[, seq_len(T)] <- stats::plogis(E0[, seq_len(T)] + corr)
    am(P)
  }
  jobs <- list()
  for (y in ty) {
    sc <- unique(ob_all$scene[ob_all$hyear == y])
    jobs[[length(jobs) + 1]] <- list(hyear = y, k = NA_integer_, draw = 0L, scenes = sc)   # reference: all images
    jobs[[length(jobs) + 1]] <- list(hyear = y, k = 0L, draw = 0L, scenes = NULL)          # the model alone
    for (kk in k[k < length(sc)]) for (d in seq_len(n_draws))
      jobs[[length(jobs) + 1]] <- list(hyear = y, k = as.integer(kk), draw = d, scenes = sample(sc, kk))
  }
  E0s <- lapply(stats::setNames(ty, ty), function(y) (readRDS(cf(y)) / 100)[sub, , drop = FALSE])
  run_job <- function(j) {
    o <- if (is.null(j$scenes)) NULL else ob_all[ob_all$hyear == j$hyear & ob_all$scene %in% j$scenes, ]
    m <- recon_metrics(E0s[[as.character(j$hyear)]], o)
    data.frame(hyear = j$hyear, k = j$k, draw = j$draw, pix = pixels$pix[sub], m)
  }
  thr <- max(1L, as.integer(s$threads %||% 1L))
  res <- if (thr > 1 && .Platform$OS.type == "unix") parallel::mclapply(jobs, run_job, mc.cores = thr, mc.preschedule = FALSE) else
    lapply(jobs, run_job)
  bad <- vapply(res, inherits, logical(1), "try-error")
  if (any(bad)) stop("image_sensitivity(): ", as.character(res[[which(bad)[1]]]))
  res <- do.call(rbind, res)
  ref <- res[is.na(res$k), c("hyear", "pix", "scd", "sdd", "onset")]
  thin <- res[!is.na(res$k), ]
  x <- merge(thin, ref, by = c("hyear", "pix"), suffixes = c("", "_ref"))
  # year-to-year variation of the landscape means in the reconstruction (all its years, all pixels)
  rc <- read_csv_any(rfile(ls, "annual_recon.csv.gz"))
  yr_sd <- function(v) {
    a <- rc[[v]]; if (v == "sdd") a[a >= 367] <- NA
    stats::sd(tapply(a, rc$hyear, mean, na.rm = TRUE), na.rm = TRUE)
  }
  sds <- c(scd = yr_sd("scd"), sdd = if (seasonal) yr_sd("sdd") else NA, onset = if (seasonal) yr_sd("onset") else NA)
  # per draw: error of the landscape mean (what trends see) and pixel mean absolute error
  dr <- do.call(rbind, lapply(split(x, list(x$hyear, x$k, x$draw), drop = TRUE), function(d) {
    e <- function(v) {
      a <- d[[v]]; b <- d[[paste0(v, "_ref")]]
      if (v == "sdd") { a[a >= 367] <- NA; b[b >= 367] <- NA }
      ok <- is.finite(a) & is.finite(b)
      if (sum(ok) < 10) return(c(NA_real_, NA_real_))
      c(abs(mean(a[ok]) - mean(b[ok])), mean(abs(a[ok] - b[ok])))
    }
    es <- e("scd"); ed <- e("sdd"); eo <- e("onset")
    data.frame(hyear = d$hyear[1], k = d$k[1], draw = d$draw[1],
               scd_landscape_err = es[1], scd_pixel_mae = es[2], sdd_landscape_err = ed[1], sdd_pixel_mae = ed[2],
               onset_landscape_err = eo[1], onset_pixel_mae = eo[2])
  }))
  sm <- stats::aggregate(dr[, -(1:3)], by = list(k = dr$k), FUN = function(v) mean(v, na.rm = TRUE))
  sm$n <- as.integer(table(dr$k)[as.character(sm$k)])
  for (v in c("scd", "sdd", "onset")) sm[[paste0(v, "_rel_err")]] <- sm[[paste0(v, "_landscape_err")]] / sds[[v]]
  sm$year_sd_scd <- sds[["scd"]]
  # more images cannot make a year worse: a non-increasing curve through the means (weighted by the
  # draws) takes out the noise of the few draws
  for (v in c("scd", "sdd", "onset")) {
    e <- sm[[paste0(v, "_landscape_err")]]
    sm[[paste0(v, "_err_smooth")]] <- if (all(is.finite(e))) decreasing_fit(e, sm$n) else NA_real_
    sm[[paste0(v, "_rel_err_smooth")]] <- sm[[paste0(v, "_err_smooth")]] / sds[[v]]
  }
  # images a year needs for its snow days to be within 0.3 of the year-to-year SD
  need <- images_needed(sm$k, sm$scd_rel_err_smooth, 0.3)
  sm$images_needed_scd <- need
  # expected snow-day error of every image year from its number of images (interpolated on log(k + 1))
  yy <- data.frame(hyear = yrs_all, n_images = as.integer(nsc))
  f <- function(n) stats::approx(log1p(sm$k), sm$scd_err_smooth, xout = log1p(n), rule = 2)$y
  yy$scd_err_expected <- round(f(yy$n_images), 2)
  yy$scd_rel_err_expected <- round(yy$scd_err_expected / sds[["scd"]], 3)
  utils::write.csv(sm, rpath(ls, "diagnostics", "image_sensitivity.csv"), row.names = FALSE)
  utils::write.csv(dr, rpath(ls, "diagnostics", "image_sensitivity_draws.csv"), row.names = FALSE)
  utils::write.csv(yy, rpath(ls, "diagnostics", "image_sensitivity_years.csv"), row.names = FALSE)
  if (plot) image_sensitivity_plot(sm, ls$site_name, rpath(ls, "diagnostics", "image_sensitivity.png"))
  msg("%s: image thinning (%d years, %d pixels, %d runs, %.1f min): snow-day error of a year %.1f d with the model alone (%.2f of the year-to-year SD), %.1f d with %d images (%.2f); within 0.3 of the SD %s",
      ls$site_name, length(ty), length(sub), length(jobs), as.numeric(Sys.time() - t_start, units = "mins"),
      sm$scd_err_smooth[1], sm$scd_rel_err_smooth[1], sm$scd_err_smooth[nrow(sm)], sm$k[nrow(sm)], sm$scd_rel_err_smooth[nrow(sm)],
      if (is.na(need)) sprintf("not reached with %d images", max(sm$k)) else if (need == 0) "with the model alone" else
        sprintf("from about %.0f images a year", need))
  invisible(list(summary = sm, draws = dr, years = yy))
}

image_sensitivity_plot <- function(sm, site, file) {
  grDevices::png(file, width = 6, height = 4.4, units = "in", res = 150, pointsize = 10)
  on.exit(grDevices::dev.off())
  graphics::layout(matrix(1:2, 2), heights = c(4, 0.5))
  graphics::par(mar = c(3.4, 4.2, 2.2, 0.8), mgp = c(2.2, 0.6, 0), las = 1, tcl = -0.3, bty = "l")
  v <- c(scd = "snow days", sdd = "melt-out", onset = "onset")
  cols <- c(scd = "#1f5fa8", sdd = "#c0392b", onset = "#2a9d8f"); pch <- c(scd = 16, sdd = 17, onset = 15)
  have <- names(v)[vapply(names(v), function(m) any(is.finite(sm[[paste0(m, "_rel_err")]])), logical(1))]
  ymax <- max(0.35, unlist(sm[paste0(have, "_rel_err")]), na.rm = TRUE) * 1.05
  graphics::plot(NA, xlim = range(sm$k), ylim = c(0, ymax), xlab = "Images in the year (0 = model only)",
                 ylab = "Error of the year's mean / year-to-year SD")
  graphics::abline(h = 0.3, lty = 2, col = "grey55")
  for (m in have) {
    graphics::points(sm$k, sm[[paste0(m, "_rel_err")]], col = cols[m], pch = pch[m])
    graphics::lines(sm$k, sm[[paste0(m, "_rel_err_smooth")]], col = cols[m], lwd = 1.5)
  }
  graphics::title(main = paste0(site, ": how many images a year needs"), adj = 0, font.main = 1, cex.main = 1, line = 0.8)
  graphics::par(mar = c(0, 4.2, 0, 0.8)); graphics::plot.new()
  graphics::legend("topleft", v[have], col = cols[have], pch = pch[have], lwd = 1.5, bty = "n", cex = 0.85,
                   ncol = length(have), inset = c(0, 0))
  graphics::legend("bottomleft", "points: mean of the draws; lines: non-increasing fit", bty = "n", cex = 0.8,
                   text.col = "#6B6B6B")
}

# weighted non-increasing least-squares fit (pool adjacent violators)
decreasing_fit <- function(y, w = rep(1, length(y))) {
  v <- y; ww <- w; n <- rep(1L, length(y)); i <- 1L
  while (i < length(v)) {
    if (v[i] < v[i + 1]) {
      v[i] <- (v[i] * ww[i] + v[i + 1] * ww[i + 1]) / (ww[i] + ww[i + 1]); ww[i] <- ww[i] + ww[i + 1]; n[i] <- n[i] + n[i + 1]
      v <- v[-(i + 1)]; ww <- ww[-(i + 1)]; n <- n[-(i + 1)]
      if (i > 1) i <- i - 1L
    } else i <- i + 1L
  }
  rep(v, n)
}

# smallest number of images (interpolated on log(k + 1)) at which the curve reaches `level`;
# 0 if the model alone does, NA if never
images_needed <- function(k, e, level) {
  if (!any(is.finite(e))) return(NA_real_)
  if (e[1] <= level) return(0)
  j <- which(e <= level)[1]
  if (is.na(j)) return(NA_real_)
  x <- log1p(k[c(j - 1, j)]); y <- e[c(j - 1, j)]
  round(expm1(x[1] + (level - y[1]) * diff(x) / diff(y)), 1)
}
