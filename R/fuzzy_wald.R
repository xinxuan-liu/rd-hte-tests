# Local linear Wald estimator of the shift in the fuzzy design:
# jump of Y at the cutoff over the jump of D, triangular kernel, same
# weights for both. x is the running variable minus the cutoff.
# Bandwidth: fuzzy h_CCT * n^(1/5 - 1/sm).

fuzzy_wald <- function(y, x, D, sm = 4.5) {
  n  <- length(y)
  w  <- as.integer(x >= 0)
  xs <- abs(x)

  # Bandwidth of Calonico, Cattaneo and Titiunik (2014) for the fuzzy design
  h_cct <- tryCatch(
    rdrobust::rdbwselect(y, x, fuzzy = D, bwselect = "mserd")$bws[1, 1],
    error = function(e) rdrobust::rdbwselect(y, x, bwselect = "mserd")$bws[1, 1]
  )
  bw <- h_cct * n^(1/5 - 1/sm)

  om0 <- ll_weights(xs[w == 0], bw)
  om1 <- ll_weights(xs[w == 1], bw)
  if (is.null(om0) || is.null(om1)) stop("fuzzy_wald: local linear fit not defined")

  # Jump of the outcome and first-stage jump
  rf <- sum(om1 * y[w == 1]) - sum(om0 * y[w == 0])
  pi_hat <- sum(om1 * D[w == 1]) - sum(om0 * D[w == 0])
  if (!is.finite(pi_hat) || abs(pi_hat) < 1e-8) stop("fuzzy_wald: first stage not defined")

  list(delta_hat = rf / pi_hat, pi_hat = pi_hat, bw = bw)
}
