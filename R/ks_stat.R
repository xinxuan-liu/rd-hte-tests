# Two-sample KS statistic at the cutoff.
# y is the recentered outcome, w the group labels.

ks_stat <- function(y, x, w, bw, cutoff = 0) {
  n <- length(y)
  ygrid <- quantile(y, probs = seq(0.001, 0.999, length.out = 300))
  est <- rd_cdf(y, x, w, bw, ygrid, cutoff)
  A <- (24 / 5)^(-0.5)
  V <- sqrt(n * bw * est$f / 2) * A * (est$F1 - est$F0)
  max(abs(na.omit(V)))
}
