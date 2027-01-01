# Prepivoted KS permutation test (PKS).
#
# The KS statistic K is replaced by R = bootstrap cdf of K evaluated at K,
# on the observed sample and on every permuted sample; the test rejects for
# large R. See Chung and Romano (2016) and Fogarty (2021).
#
# A sample is a pair of unit ids (ids0, ids1) with multiplicities
# (cnt0, cnt1). ctx holds what is fixed across samples.

# Weighted step-function CDF at the points `at`
wcdf_at <- function(y, om, at) {
  o  <- order(y)
  cs <- c(0, cumsum(om[o]))
  cs[findInterval(at, y[o]) + 1L]
}

# Local linear jump of the recentered outcome at the cutoff
jump_est <- function(ctx, ids0, ids1, cnt0 = 1, cnt1 = 1) {
  om0 <- ll_weights(ctx$xs[ids0], ctx$bw_delta, cnt0)
  om1 <- ll_weights(ctx$xs[ids1], ctx$bw_delta, cnt1)
  if (is.null(om0) || is.null(om1)) return(NA_real_)
  sum(om1 * ctx$y[ids1]) - sum(om0 * ctx$y[ids0])
}

# Boundary density of the outcome of side 1 on the grid
boundary_density <- function(ctx, ids1) {
  y1 <- ctx$y[ids1]
  oc1 <- ll_weights(ctx$xs[ids1], ctx$bw_cdf)
  if (is.null(oc1)) return(NULL)
  inb <- oc1 != 0
  hy <- 1.06 * sd(y1[inb]) * sum(inb)^(-1/5)
  sapply(ctx$ygrid, function(t) sum(oc1 * dnorm((t - y1) / hy)) / hy)
}

# CDF gap F1 - F0 on the grid and K = scale * sup|gap|.
# refit = TRUE removes the jump of this sample from side 1 first.
ks_gap <- function(ctx, ids0, ids1, cnt0 = 1, cnt1 = 1, refit = FALSE) {
  y0 <- ctx$y[ids0]; x0 <- ctx$xs[ids0]
  y1 <- ctx$y[ids1]; x1 <- ctx$xs[ids1]
  delta_r <- 0
  if (refit) {
    om0 <- ll_weights(x0, ctx$bw_delta, cnt0); om1 <- ll_weights(x1, ctx$bw_delta, cnt1)
    if (is.null(om0) || is.null(om1)) return(NULL)
    delta_r <- sum(om1 * y1) - sum(om0 * y0)
  }
  oc0 <- ll_weights(x0, ctx$bw_cdf, cnt0); oc1 <- ll_weights(x1, ctx$bw_cdf, cnt1)
  if (is.null(oc0) || is.null(oc1)) return(NULL)
  F0 <- pmin(pmax(wcdf_at(y0, oc0, ctx$ygrid), 0), 1)
  F1 <- pmin(pmax(wcdf_at(y1, oc1, ctx$ygrid + delta_r), 0), 1)
  d  <- F1 - F0
  list(K = ctx$scale * max(abs(d)), diff = d, delta_r = delta_r)
}

# Prepivoting: R = share of bootstrap statistics below K.
# Each side is resampled from its own units. The bootstrap gap is centered
# at the gap of this sample, and the re-estimated shift enters through the
# density, f(y) * (delta* - delta).
prepivot <- function(ctx, ids0, ids1, B_boot) {
  base <- ks_gap(ctx, ids0, ids1, refit = TRUE)
  if (is.null(base)) return(NULL)
  n0 <- length(ids0); n1 <- length(ids1)
  fhat <- boundary_density(ctx, ids1)
  if (is.null(fhat)) return(NULL)
  diff0 <- ks_gap(ctx, ids0, ids1)$diff

  Kb <- rep(NA_real_, B_boot)
  for (b in seq_len(B_boot)) {
    c0 <- as.vector(rmultinom(1, n0, rep(1, n0)))
    c1 <- as.vector(rmultinom(1, n1, rep(1, n1)))
    tf <- ks_gap(ctx, ids0, ids1, c0, c1)
    ds <- jump_est(ctx, ids0, ids1, c0, c1)
    if (!is.null(tf) && is.finite(ds))
      Kb[b] <- ctx$scale * max(abs(tf$diff - diff0 + fhat * (ds - base$delta_r)))
  }
  ok <- is.finite(Kb)
  list(R = mean(Kb[ok] <= base$K), K = base$K, n_ok = sum(ok))
}

# Quantities fixed across permutations and bootstrap draws.
# delta = NULL estimates the shift; a number uses it as the known shift.
pks_context <- function(y, x, cutoff = 0, sm = 4.5, grid_size = 300,
                        delta = NULL) {
  n  <- length(y)
  x  <- x - cutoff; cutoff <- 0
  w  <- as.integer(x >= cutoff)
  xs <- abs(x - cutoff)

  # Shift
  bw_delta <- bw_rule(y, x, sm)
  om0 <- ll_weights(xs[w == 0], bw_delta)
  om1 <- ll_weights(xs[w == 1], bw_delta)
  if (is.null(om0) || is.null(om1)) stop("pks_context: shift not defined")
  delta_hat <- if (is.null(delta)) sum(om1 * y[w == 1]) - sum(om0 * y[w == 0]) else delta

  # Recentering
  y_re <- y - delta_hat * w
  bw_cdf <- bw_rule(y_re, x, sm)
  ygrid  <- as.numeric(quantile(y_re, probs = seq(0.001, 0.999, length.out = grid_size)))
  f  <- as.numeric(predict(locfit::locfit(~xs, ev = 0, alpha = c(0, bw_cdf))))

  list(y = y_re, xs = xs, w = w, n = n, bw_delta = bw_delta, bw_cdf = bw_cdf,
       delta_hat = delta_hat, ygrid = ygrid, f = f,
       scale = sqrt(n * bw_cdf * f / 2) * (24/5)^(-0.5))
}

# Returns p_value (ties in R broken by K) and its components.
pks_test <- function(y, x, cutoff = 0, sm = 4.5, B_perm = 499, B_boot = 499,
                     delta = NULL) {
  ctx  <- pks_context(y, x, cutoff, sm, delta = delta)
  ids0 <- which(ctx$w == 0); ids1 <- which(ctx$w == 1)
  n1   <- length(ids1)

  # Observed sample
  obs <- prepivot(ctx, ids0, ids1, B_boot)
  if (is.null(obs)) stop("pks_test: statistic not defined on the observed sample")

  # Permuted samples: a random subset of n1 units becomes side 1
  Rm <- Km <- rep(NA_real_, B_perm)
  for (m in seq_len(B_perm)) {
    p1 <- sample.int(ctx$n, n1)
    r  <- prepivot(ctx, setdiff(seq_len(ctx$n), p1), p1, B_boot)
    if (!is.null(r)) { Rm[m] <- r$R; Km[m] <- r$K }
  }
  ok <- is.finite(Rm); Rm <- Rm[ok]; Km <- Km[ok]; M <- length(Rm)

  list(p_value = (1 + sum(Rm > obs$R | (Rm == obs$R & Km >= obs$K))) / (M + 1),
       p_R     = (1 + sum(Rm >= obs$R)) / (M + 1),
       p_K     = (1 + sum(Km >= obs$K)) / (M + 1),
       p_boot  = 1 - obs$R,
       R_obs = obs$R, K_obs = obs$K, delta_hat = ctx$delta_hat,
       bw_delta = ctx$bw_delta, bw_cdf = ctx$bw_cdf,
       n_perm_ok = M, n_boot_ok = obs$n_ok)
}
