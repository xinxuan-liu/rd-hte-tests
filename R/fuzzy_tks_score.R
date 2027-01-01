# Grid and complier score of the TKS test in the fuzzy design.
#
# The score direction is the difference across the cutoff of the densities
# of the untreated adjusted outcome, each weighted by the untreated share.
# Under H0 it estimates s_C * f_{Y(0)|C}.
#
#   y     : adjusted outcome Y - delta * D
#   x     : running variable minus the cutoff
#   h_cct : h_CCT of the adjusted outcome, before undersmoothing
# Returns the list that tks_stat() takes as `pre`.

fuzzy_tks_precompute <- function(y, x, w, D, h_cct, trim = 0.05) {
  n <- length(y)
  p <- min(3L * n, max(200L, n))

  # Quantile grid of the adjusted outcome below the cutoff
  t <- seq(trim, 1 - trim, length.out = p)
  y_grid <- quantile(y[w == 0], probs = t)

  # Boundary weights with bandwidth 2 * h_CCT
  xs <- abs(x)
  om_l <- ll_weights(xs[w == 0], 2 * h_cct)
  om_r <- ll_weights(xs[w == 1], 2 * h_cct)
  if (is.null(om_l) || is.null(om_r)) stop("fuzzy_tks_precompute: boundary weights not defined")

  # Untreated units on each side
  a_l <- 1 - D[w == 0]; y_l <- y[w == 0]
  a_r <- 1 - D[w == 1]; y_r <- y[w == 1]
  inl <- a_l == 1 & om_l != 0
  if (sum(inl) < 5) stop("fuzzy_tks_precompute: too few untreated units in the score window")

  # Difference of the untreated densities on the grid
  hy <- 2 * 1.06 * sd(y_l[inl]) * sum(inl)^(-1/5)
  h_diff <- sapply(y_grid, function(yy) {
    sum(om_l * a_l * dnorm((yy - y_l) / hy)) / hy - sum(om_r * a_r * dnorm((yy - y_r) / hy)) / hy
  })

  # Derivative along the grid by local polynomial smoothing
  lp <- KernSmooth::locpoly(x = t, y = h_diff, drv = 1, degree = 3, bandwidth = 1.5 * h_cct)
  score <- approx(lp$x, lp$y, xout = t, rule = 2)$y

  list(y_grid = y_grid, t = t, p = p, score = score)
}
