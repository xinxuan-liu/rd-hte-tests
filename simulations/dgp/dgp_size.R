# Size designs of the Monte Carlo study (DGP 1, 2, 3).
#
#   Y = 0.5 X - 0.4 X^2 + 0.3 W + 0.5 W^2 + delta * D + u,  D = 1{X >= 0},
#   W ~ U[0, 1], and
#     DGP 1: X ~ U[-1, 1]
#     DGP 2: X ~ 2 Beta(2, 2) - 1
#     DGP 3: X ~ 2 Beta(2, 3) - 1
#   error = "t5" or "normal".

dgp_size <- function(n, dgp = 1, error = c("t5", "normal"), delta = 1) {
  error <- match.arg(error)
  if (!dgp %in% 1:3) stop("dgp must be 1, 2 or 3")

  W <- runif(n, 0, 1)
  x <- switch(as.character(dgp),
              "1" = runif(n, -1, 1),
              "2" = 2 * rbeta(n, 2, 2) - 1,
              "3" = 2 * rbeta(n, 2, 3) - 1)
  D <- as.integer(x >= 0)
  u <- if (error == "normal") rnorm(n) else rt(n, df = 5)

  m <- 0.5 * x - 0.4 * x^2 + 0.3 * W + 0.5 * W^2
  data.frame(x = x, W = W, D = D, y = m + delta * D + u)
}
