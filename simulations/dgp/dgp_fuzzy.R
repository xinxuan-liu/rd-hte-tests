# Fuzzy DGPs 1-3 of the appendix "Simulations for the Fuzzy Design".
#
#   D = 1{alpha0 + alpha1 * 1(X >= 0) + alpha2 * W + u > 0}
#   Y = m(X, W) + delta * D + eps,   eps = rho * u + sqrt(1 - rho^2) * e
#   m(X, W) = 0.5 X - 0.4 X^2 + 0.3 W + 0.5 W^2,   W ~ Unif[0, 1],   u, e ~ N(0, 1)
#
# Running variable: Unif[-1, 1] (Fuzzy DGP 1), 2 Beta(2, 2) - 1 (Fuzzy DGP 2),
# 2 Beta(2, 3) - 1 (Fuzzy DGP 3). Every unit has effect delta, so H0 holds.

dgp_fuzzy <- function(n, dgp = 1, delta = 1, alpha0 = -1, alpha1 = 1.5,
                      alpha2 = 0.5, rho = 0.5) {
  X <- switch(as.character(dgp),
    "1" = runif(n, -1, 1),
    "2" = 2 * rbeta(n, 2, 2) - 1,
    "3" = 2 * rbeta(n, 2, 3) - 1,
    stop("dgp_fuzzy: dgp must be 1, 2 or 3")
  )
  W <- runif(n, 0, 1)
  e <- rnorm(n)
  u <- rnorm(n)
  eps <- rho * u + sqrt(1 - rho^2) * e

  # Take-up
  D <- as.integer(alpha0 + alpha1 * as.integer(X >= 0) + alpha2 * W + u > 0)

  # Outcome
  m <- 0.5 * X - 0.4 * X^2 + 0.3 * W + 0.5 * W^2
  Y <- m + delta * D + eps

  data.frame(x = X, W = W, D = D, y = Y)
}
