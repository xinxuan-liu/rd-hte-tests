# Khmaladze-transformed KS statistic (TKS).

# Score f'/f of the weighted Gaussian kernel density of y0 on y_grid
score_kde <- function(y0, y_grid, h, wts) {
  u  <- outer(y_grid, y0, "-") / h
  f  <- as.vector(dnorm(u) %*% wts) / h
  df <- as.vector((-u * dnorm(u)) %*% wts) / h^2
  df / pmax(f, 1e-12)
}

# Grid and score, computed once on the observed sample and held fixed
# across permutations.
#   score_xbw : window of the score in the running variable
#   score_c   : constant in the outcome bandwidth of the score
#   trim      : fraction trimmed from each tail of the grid
tks_precompute <- function(y, x, w, cutoff = 0, score_xbw, score_c = 3,
                           trim = 0.05, grid_eps = 1e-6) {
  n <- length(y)
  p <- min(3L * n, max(200L, n))

  # Quantile grid of the untreated outcome
  t <- seq(max(grid_eps, trim), min(1 - grid_eps, 1 - trim), length.out = p)
  y_grid <- quantile(y[w == 0], probs = t)

  # Boundary density of the untreated outcome and its score
  y0 <- y[w == 0]; xs0 <- abs(x[w == 0] - cutoff)
  om <- ll_weights(xs0, score_xbw)
  inw <- xs0 <= score_xbw; m_in <- sum(inw)
  if (is.null(om) || m_in < 2L) stop("tks_precompute: too few untreated units in the score window")
  hy <- score_c * 1.06 * sd(y0[inw]) * m_in^(-1/5)
  score <- score_kde(y0, y_grid, hy, om)

  list(y_grid = y_grid, t = t, p = p, score = score, m_in = m_in, hy = hy)
}

# Returns the transformed process on the grid (process = TRUE) or its sup.
tks_stat <- function(y, x, w, bw, pre, cutoff = 0, process = FALSE) {
  n <- length(y); p <- pre$p

  est <- rd_cdf(y, x, w, bw, pre$y_grid, cutoff)
  gap <- est$F1 - est$F0

  # Backward recursive projection on (1, score)
  X  <- cbind(1, pre$score[1:(p - 1)])[(p - 1):1, ]
  yy <- rev(diff(gap))
  if (any(!is.finite(X)) || any(!is.finite(yy))) stop("tks_stat: non-finite input")
  bhat <- quantreg::lm.fit.recursive(X, yy, int = FALSE)[, (p - 1):1]

  # Compensator
  comp <- c(0, cumsum(diag(cbind(1, pre$score) %*% bhat)))

  A <- (24 / 5)^(-0.5)
  V <- sqrt(n * bw * as.numeric(est$f) / 2) * A * (gap - comp)
  if (process) return(V)
  max(abs(na.omit(V)))
}
