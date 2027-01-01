# Prepivoted KS permutation test (PKS) in a fuzzy design, computed on the
# adjusted outcome Y - delta_hat * D.
#
# Follows pks_test.R with two changes. The shift is re-estimated in
# linearized form: the local linear jump of the adjusted outcome divided by
# the first-stage jump of the observed sample. The drift term is the
# difference across the cutoff of the densities of the treated adjusted
# outcome, each weighted by the treated share.
#
# A sample is a pair of unit ids (ids0, ids1) with multiplicities
# (cnt0, cnt1); the triples (x, adjusted y, D) move together.

# Linearized shift error on a sample
fuzzy_shift_error <- function(ctx, ids0, ids1, cnt0 = 1, cnt1 = 1) {
  om0 <- ll_weights(ctx$xs[ids0], ctx$bw_delta, cnt0)
  om1 <- ll_weights(ctx$xs[ids1], ctx$bw_delta, cnt1)
  if (is.null(om0) || is.null(om1)) return(NULL)
  rf <- sum(om1 * ctx$y[ids1]) - sum(om0 * ctx$y[ids0])
  rf / ctx$pi_hat
}

# CDF gap F1 - F0 of (adjusted y - e * D) on the grid and K = scale * sup|gap|
fuzzy_ks_gap <- function(ctx, ids0, ids1, cnt0 = 1, cnt1 = 1, e = 0) {
  oc0 <- ll_weights(ctx$xs[ids0], ctx$bw_cdf, cnt0)
  oc1 <- ll_weights(ctx$xs[ids1], ctx$bw_cdf, cnt1)
  if (is.null(oc0) || is.null(oc1)) return(NULL)
  y0 <- ctx$y[ids0] - e * ctx$D[ids0]
  y1 <- ctx$y[ids1] - e * ctx$D[ids1]
  F0 <- pmin(pmax(wcdf_at(y0, oc0, ctx$ygrid), 0), 1)
  F1 <- pmin(pmax(wcdf_at(y1, oc1, ctx$ygrid), 0), 1)
  d  <- F1 - F0
  list(K = ctx$scale * max(abs(d)), diff = d)
}

# Drift direction: boundary density of the treated units, side 1 minus side 0
fuzzy_drift_density <- function(ctx, ids0, ids1) {
  side <- function(ids) {
    oc <- ll_weights(ctx$xs[ids], ctx$bw_cdf)
    if (is.null(oc)) return(NULL)
    tr <- ctx$D[ids] == 1L
    if (sum(tr & oc != 0) < 5) return(rep(0, length(ctx$ygrid)))
    yt <- ctx$y[ids][tr]; ot <- oc[tr]
    inb <- ot != 0
    hy <- 1.06 * sd(yt[inb]) * sum(inb)^(-1/5)
    if (!is.finite(hy) || hy <= 0) return(NULL)
    sapply(ctx$ygrid, function(t) sum(ot * dnorm((t - yt) / hy)) / hy)
  }
  d1 <- side(ids1); d0 <- side(ids0)
  if (is.null(d1) || is.null(d0)) return(NULL)
  d1 - d0
}

# Prepivoting: R = share of bootstrap statistics below K.
# Each side is resampled from its own units and the bootstrap gap is
# centered at the gap of this sample.
fuzzy_prepivot <- function(ctx, ids0, ids1, B_boot) {
  e <- fuzzy_shift_error(ctx, ids0, ids1)
  if (is.null(e) || !is.finite(e)) return(NULL)
  base <- fuzzy_ks_gap(ctx, ids0, ids1, e = e)
  g0   <- fuzzy_ks_gap(ctx, ids0, ids1)
  if (is.null(base) || is.null(g0)) return(NULL)
  drift <- fuzzy_drift_density(ctx, ids0, ids1)
  if (is.null(drift)) return(NULL)
  n0 <- length(ids0); n1 <- length(ids1)

  Kb <- rep(NA_real_, B_boot)
  for (b in seq_len(B_boot)) {
    c0 <- as.vector(rmultinom(1, n0, rep(1, n0)))
    c1 <- as.vector(rmultinom(1, n1, rep(1, n1)))
    gb <- fuzzy_ks_gap(ctx, ids0, ids1, c0, c1)
    eb <- fuzzy_shift_error(ctx, ids0, ids1, c0, c1)
    if (!is.null(gb) && !is.null(eb) && is.finite(eb))
      Kb[b] <- ctx$scale * max(abs(gb$diff - g0$diff + drift * (eb - e)))
  }
  ok <- is.finite(Kb)
  list(R = mean(Kb[ok] <= base$K), K = base$K, n_ok = sum(ok))
}

# Quantities fixed across permutations and bootstrap draws.
# delta = NULL estimates the shift; a number uses it as the known shift.
fuzzy_pks_context <- function(y, x, D, cutoff = 0, sm = 4.5, grid_size = 300, delta = NULL) {
  x  <- x - cutoff
  n  <- length(y)
  w  <- as.integer(x >= 0)
  xs <- abs(x)

  # Shift
  wald <- fuzzy_wald(y, x, D, sm)
  delta_hat <- if (is.null(delta)) wald$delta_hat else delta

  # Adjusted outcome
  y_adj  <- y - delta_hat * D
  bw_cdf <- rdrobust::rdbwselect(y_adj, x, bwselect = "mserd")$bws[1, 1] * n^(1/5 - 1/sm)
  ygrid  <- as.numeric(quantile(y_adj, probs = seq(0.001, 0.999, length.out = grid_size)))
  f  <- as.numeric(predict(locfit::locfit(~xs, ev = 0, alpha = c(0, bw_cdf))))

  list(y = y_adj, D = D, xs = xs, w = w, n = n, bw_delta = wald$bw, bw_cdf = bw_cdf,
       delta_hat = delta_hat, pi_hat = wald$pi_hat, ygrid = ygrid, f = f,
       scale = sqrt(n * bw_cdf * f / 2) * (24/5)^(-0.5))
}

# Returns p_value (ties in R broken by K) and its components.
fuzzy_pks_test <- function(y, x, D, cutoff = 0, sm = 4.5, B_perm = 499, B_boot = 499,
                           delta = NULL) {
  ctx  <- fuzzy_pks_context(y, x, D, cutoff, sm, delta = delta)
  ids0 <- which(ctx$w == 0); ids1 <- which(ctx$w == 1)
  n1   <- length(ids1)

  # Observed sample
  obs <- fuzzy_prepivot(ctx, ids0, ids1, B_boot)
  if (is.null(obs)) stop("fuzzy_pks_test: statistic not defined on the observed sample")

  # Permuted samples: a random subset of n1 units becomes side 1
  Rm <- Km <- rep(NA_real_, B_perm)
  for (m in seq_len(B_perm)) {
    p1 <- sample.int(ctx$n, n1)
    r  <- fuzzy_prepivot(ctx, setdiff(seq_len(ctx$n), p1), p1, B_boot)
    if (!is.null(r)) { Rm[m] <- r$R; Km[m] <- r$K }
  }
  ok <- is.finite(Rm); Rm <- Rm[ok]; Km <- Km[ok]; M <- length(Rm)

  list(p_value = (1 + sum(Rm > obs$R | (Rm == obs$R & Km >= obs$K))) / (M + 1),
       p_R     = (1 + sum(Rm >= obs$R)) / (M + 1),
       p_K     = (1 + sum(Km >= obs$K)) / (M + 1),
       p_boot  = 1 - obs$R,
       R_obs = obs$R, K_obs = obs$K, delta_hat = ctx$delta_hat, pi_hat = ctx$pi_hat,
       bw_delta = ctx$bw_delta, bw_cdf = ctx$bw_cdf,
       n_perm_ok = M, n_boot_ok = obs$n_ok)
}
