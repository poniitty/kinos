# ==========================================================================
# image_number_trend.R
#
# Do changing numbers of images give the reconstructed snow series a trend?
#
# The images pull a year's reconstruction from the daily model towards what they show. Recent years have two
# to three times more images than the years before 1999. Where the model is biased at a pixel, the bias is
# therefore corrected more in recent years, and that can look like a trend. Test: the years from 2013 are
# thinned to the image numbers of 1984-1998 (random scenes, several draws) and reconstructed again from the
# same model curves; the difference between the trends with all images and with the thinned years is the
# part that the image numbers make.
#
# Rscript data-raw/image_number_trend.R <kinos folder of the site> [draws, default 6]
#
# Needs the work folders of the landscape (run it before clean_kinos()); changes nothing there but writes
# results/diagnostics/image_number_trend.csv. About a minute of one core per draw for 1000 pixels.
#
# Results of 30 December 2026 (0.0.0.9006, 6 draws; days per decade, 1984-2026):
#   landscape     images a year   metric    trend (SE)     made by the image numbers   share of the variance between pixels
#   Kilpisjarvi   13 -> 40        sdd       -2.2 (1.0)     -0.03                        8 %
#                                 scd       -5.2 (1.3)     -0.23                        3 %
#   Kosciuszko    32 -> 68        sdd       -5.2 (2.1)     +0.38                       14 %
#                                 scd       -3.8 (2.2)     +0.21                        9 %
# They depend a little on the draws: six others gave -0.04 and -0.28 at Kilpisjarvi.
# ==========================================================================
library(kinos)
arg <- commandArgs(TRUE)
if (!length(arg)) stop("Give the kinos folder of a site")
n_draws <- if (length(arg) > 1) as.integer(arg[2]) else 6L
early <- 1984:1998; late_from <- 2013

k  <- asNamespace("kinos")
ls <- load_landscape(arg[1])
px <- k$read_pixels(ls); ssn <- k$season_of(ls); s <- ls$settings
seasonal <- ssn$regime != "aseasonal"
obs <- readRDS(k$lpath(ls, "obs.rds"))
obs <- obs[!obs$scene %in% k$removed_scenes(ls), ]
obs$off <- tryCatch(k$obs_offset(ls, obs), error = function(e) 0)
# the settings of the landscape's own reconstruction, without its posterior draws
ac <- utils::modifyList(k$kinos_defaults()$assim, if (is.null(s$assim)) list() else s$assim)
st <- ls$steps$reconstruction
if (!is.null(st$pixel_sd)) ac$sd[["pixel"]] <- st$pixel_sd
if (!is.null(st$ell_scale)) ac$ell_scale <- st$ell_scale
ac$n_samples <- 0
mpar <- list(min_run = s$metrics$min_run_days, start_month = ssn$start, seasonal = seasonal)

curve <- function(y) k$lpath(ls, "curves", sprintf("curve_%d.rds", y))
yrs <- sort(unique(obs$hyear)); yrs <- yrs[yrs >= min(early) & file.exists(curve(yrs))]
if (!length(yrs)) stop("No model curves of the image years: run fit_snow_model() (clean_kinos() removes them)")
n_img <- tapply(obs$scene, obs$hyear, function(z) length(unique(z)))[as.character(yrs)]
if (sum(yrs %in% early) < 5 || sum(yrs >= late_from) < 5) stop("Fewer than 5 image years before 1999 or from 2013 on")

# the daily series of the test go to a folder of their own, not over those of the landscape
tmp <- tempfile("image_trend"); dir.create(file.path(tmp, "curves"), recursive = TRUE); dir.create(file.path(tmp, "daily"))
invisible(file.symlink(normalizePath(curve(yrs)), file.path(tmp, "curves", basename(curve(yrs)))))
threads <- max(1L, as.integer(if (is.null(s$threads)) 1L else s$threads))
reconstruct <- function(scenes_of) {
  jobs <- lapply(yrs, function(y) {
    o <- obs[obs$hyear == y, ]; sc <- scenes_of(y)
    list(file = file.path(tmp, "curves", basename(curve(y))), ob = if (is.null(sc)) o else o[o$scene %in% sc, ], y = y)
  })
  r <- parallel::mclapply(jobs, k$assim_final_job, cluster = px$cluster, pix = px$pix, ac = ac, mpar = mpar,
                          mc.cores = threads, mc.preschedule = FALSE)
  if (any(vapply(r, inherits, TRUE, "try-error"))) stop("a year could not be reconstructed")
  get <- function(v) { M <- t(vapply(r, function(z) as.numeric(z[[v]]), numeric(nrow(px)))); if (v == "sdd") M[M >= 367] <- NA; M }
  list(sdd = get("sdd"), scd = get("scd"))
}
all_images <- reconstruct(function(y) NULL)
set.seed(7)
thinned <- lapply(seq_len(n_draws), function(i) reconstruct(function(y) {
  sc <- unique(obs$scene[obs$hyear == y])
  m <- sample(as.integer(n_img[yrs %in% early]), 1)
  if (y < late_from || m >= length(sc)) NULL else sample(sc, m)
}))
unlink(tmp, recursive = TRUE)

w <- if (is.null(px$design_w)) rep(1, nrow(px)) else px$design_w
trend <- function(M) { f <- k$ols_trend(as.matrix(M), yrs); list(slope = 10 * f$slope, se = 10 * f$se) }
out <- do.call(rbind, lapply(if (seasonal) c("sdd", "scd") else "scd", function(v) {
  A <- all_images[[v]]; ok <- colMeans(is.finite(A)) > 0.99
  land <- function(M) apply(M[, ok, drop = FALSE], 1, stats::weighted.mean, w = w[ok], na.rm = TRUE)
  tl <- trend(land(A)); d <- tl$slope - vapply(thinned, function(z) trend(land(z[[v]]))$slope, 0)
  # between the pixels: the mean difference over the draws, with the noise of the draws taken out
  pa <- trend(A)$slope; D <- pa - vapply(thinned, function(z) trend(z[[v]])$slope, numeric(length(pa)))
  g <- is.finite(rowSums(D)); m <- rowMeans(D[g, , drop = FALSE])
  v_img <- max(stats::var(m) - mean(apply(D[g, , drop = FALSE], 1, stats::var)) / n_draws, 0)
  data.frame(metric = v, first_year = min(yrs), last_year = max(yrs),
             images_early = stats::median(n_img[yrs %in% early]), images_late = stats::median(n_img[yrs >= late_from]),
             trend = tl$slope, trend_se = tl$se, by_image_numbers = mean(d), draws_min = min(d), draws_max = max(d),
             share_of_se = abs(mean(d)) / tl$se, pixel_variance_share = v_img / stats::var(pa[g]), n_draws = n_draws)
}))
f <- k$rpath(ls, "diagnostics", "image_number_trend.csv")
utils::write.csv(out, f, row.names = FALSE)
print(format(out, digits = 2), row.names = FALSE)
message("Written: ", f)
