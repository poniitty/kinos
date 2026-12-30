# Theil-Sen trends ---------------------------------------------------------------------------------------
#
# The robust alternative to the least-squares trends (as in ruska's sen_trends()): per series the median
# of all pairwise slopes between years (Sen 1968), its rank-based 95 % interval and the Mann-Kendall z
# (no tie correction). A few unusual years barely move it, so it describes the typical change.

# ac: lag-1 autocorrelation of the yearly values (one value or one per unit; ols_trend()$ac): the variance of
# the Mann-Kendall statistic, and with it the interval and z, grows by (1 + ac) / (1 - ac), as in ruska.
# Y: [years x units] (NA = year missing), t: the years. Returns per unit (per year, multiply by 10 for
# per decade): slope, lo, hi (95 %), mk_z, n (years). Units with fewer than min_years years get NA.
# Column medians by one radix sort per block of units (no per-column loop), so whole maps are fast.
sen_trend <- function(Y, t, min_years = 8, block = 2000L, ac = 0) {
  Y <- as.matrix(Y); nu <- ncol(Y); ny <- nrow(Y)
  ac <- rep_len(ifelse(is.finite(ac), pmin(pmax(ac, 0), 0.9), 0), nu)
  out <- list(slope = rep(NA_real_, nu), lo = rep(NA_real_, nu), hi = rep(NA_real_, nu),
              mk_z = rep(NA_real_, nu), n = colSums(!is.na(Y)))
  use <- which(out$n >= min_years)
  if (!length(use) || ny < 2) return(out)
  ij <- which(upper.tri(diag(ny)), arr.ind = TRUE)
  i1 <- ij[, 1]; i2 <- ij[, 2]
  dt <- t[i2] - t[i1]
  np <- length(dt)
  for (b in split(use, ceiling(seq_along(use) / block))) {
    D <- Y[i2, b, drop = FALSE] - Y[i1, b, drop = FALSE]          # pairs x units
    S <- D / dt
    nb <- length(b)
    k <- colSums(!is.na(S))                                        # valid pairs per unit
    o <- order(rep(seq_len(nb), each = np), S, na.last = TRUE, method = "radix")
    Ss <- S[o]                                                     # sorted within each unit, NA last
    base <- (seq_len(nb) - 1L) * np
    at <- function(pos) Ss[base + pmin(pmax(pos, 1), pmax(k, 1))]
    med <- (at(floor((k + 1) / 2)) + at(ceiling((k + 1) / 2))) / 2
    nn <- out$n[b]
    s_mk <- colSums(sign(D), na.rm = TRUE)
    v_mk <- nn * (nn - 1) * (2 * nn + 5) / 18 * (1 + ac[b]) / (1 - ac[b])
    cc <- 1.96 * sqrt(v_mk)
    lo <- at(floor((k - cc) / 2))
    hi <- at(ceiling((k + cc) / 2) + 1)
    z <- (s_mk - sign(s_mk)) / sqrt(v_mk)
    bad <- k < 1
    med[bad] <- NA; lo[bad] <- NA; hi[bad] <- NA; z[bad] <- NA
    out$slope[b] <- med; out$lo[b] <- lo; out$hi[b] <- hi; out$mk_z[b] <- z
  }
  out
}
