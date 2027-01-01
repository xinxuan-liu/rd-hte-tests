# Local linear estimation at the cutoff, triangular kernel.

# Intercept weights of a local linear fit at 0.
# xs = distance to the cutoff, cnt = multiplicity of each unit.
# Returns NULL when the fit is not defined.
ll_weights <- function(xs, bw, cnt = 1) {
  k <- pmax(0, 1 - xs / bw) * cnt
  if (sum(k > 0) < 2) return(NULL)
  S0 <- sum(k); S1 <- sum(k * xs); S2 <- sum(k * xs^2)
  den <- S0 * S2 - S1^2
  if (!is.finite(den) || abs(den) < 1e-300) return(NULL)
  k * (S2 - S1 * xs) / den
}

# Boundary CDFs of Y on each side of the cutoff, evaluated on ygrid,
# and the density of the running variable at the cutoff.
rd_cdf <- function(y, x, w, bw, ygrid, cutoff = 0) {
  f <- predict(locfit::locfit(~x, ev = cutoff, alpha = c(0, bw)))

  side_cdf <- function(idx) {
    om <- ll_weights(abs(x[idx] - cutoff), bw)
    if (is.null(om)) return(rep(NA_real_, length(ygrid)))
    ind <- outer(y[idx], ygrid, "<=") * 1.0
    as.vector(crossprod(om, ind))
  }

  F0 <- pmin(pmax(side_cdf(which(w == 0)), 0), 1)
  F1 <- pmin(pmax(side_cdf(which(w == 1)), 0), 1)
  list(F0 = F0, F1 = F1, f = f)
}

# Jump of E[Y | X = x] at the cutoff
delta_est <- function(y, x, cutoff, bw) {
  fit0 <- locfit::locfit(y ~ x, data = data.frame(y = y[x < cutoff], x = x[x < cutoff]),
                         alpha = c(0, bw), deg = 1, kern = "triangular")
  fit1 <- locfit::locfit(y ~ x, data = data.frame(y = y[x >= cutoff], x = x[x >= cutoff]),
                         alpha = c(0, bw), deg = 1, kern = "triangular")
  predict(fit1, newdata = data.frame(x = cutoff)) - predict(fit0, newdata = data.frame(x = cutoff))
}

# Balance factor b = 2 sqrt(m0 m1) / (m0 + m1), where m_j is the kernel mass
# of group j inside the bandwidth. Multiplying the statistic by b replaces
# f/2 in its scale by the harmonic mean of the two group masses.
balance_factor <- function(xs, w, bw) {
  k  <- pmax(0, 1 - abs(xs / bw))
  m0 <- sum(k[w == 0L]); m1 <- sum(k[w == 1L])
  if (m0 <= 0 || m1 <= 0) return(NA_real_)
  2 * sqrt(m0 * m1) / (m0 + m1)
}
