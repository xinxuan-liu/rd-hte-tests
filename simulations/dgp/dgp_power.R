# Power designs of the Monte Carlo study (DGP 4, 5, 6).
#
#   Y(0) = 0.5 X - 0.4 X^2 + 0.3 W + 0.5 W^2 + u,  Y(1) = Y(0) + tau,
#   X ~ U[-1, 1], W ~ U[0, 1], u ~ t5, D = 1{X >= 0}, and
#     DGP 4: tau = 1 + 3 exp(-(X / 0.15)^2) 1{W > 0.5}
#     DGP 5: tau = 1 + 5 G,  G ~ Bernoulli(0.2)
#     DGP 6: tau = 1 + s_G,  s = (0, 3, 6) with probabilities (0.6, 0.3, 0.1)

dgp_power <- function(n, dgp = 4) {
  if (!dgp %in% 4:6) stop("dgp must be 4, 5 or 6")

  x   <- runif(n, -1, 1)
  D   <- as.integer(x >= 0)
  m0  <- 0.5 * x - 0.4 * x^2
  u   <- rt(n, df = 5)
  W   <- runif(n, 0, 1)

  if (dgp == 4) {
    tau <- 1 + 3 * exp(-(x / 0.15)^2) * as.integer(W > 0.5)
  } else if (dgp == 5) {
    G <- rbinom(n, 1, 0.2)
    tau <- 1 + 5 * as.integer(G == 1)
  } else {
    G <- sample(0:2, size = n, replace = TRUE, prob = c(0.6, 0.3, 0.1))
    tau <- 1 + c(0, 3, 6)[G + 1]
  }

  g  <- 0.3 * W + 0.5 * W^2
  y0 <- m0 + g + u
  data.frame(x = x, W = W, D = D, y = ifelse(D == 1, y0 + tau, y0), tau = tau)
}

# Mean effect at the cutoff, E[tau | X = 0]; the shift used by the Oracle test
power_delta <- function(dgp) c("4" = 2.5, "5" = 2.0, "6" = 2.5)[[as.character(dgp)]]
