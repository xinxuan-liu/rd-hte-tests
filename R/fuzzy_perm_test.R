# Permutation tests of H0: F1(y + delta) = F0(y) for compliers at the cutoff
# in a fuzzy design, computed on the adjusted outcome Y - delta * D.
#
#   tests = "naive"  KS statistic
#           "tks"    Khmaladze-transformed KS with the complier score
#           Both are computed on the same permutations when both are asked.
#   delta = NULL     the shift is the local linear Wald estimate
#           a number uses it as the known shift ("naive" is then the Oracle)
#
# The statistics are scaled by the harmonic mean of the two group masses
# inside the bandwidth (balance_factor). Permuted samples on which a
# statistic is not defined are dropped. Returns the observed statistics and
# the upper-tail permutation p-values.

fuzzy_perm_test <- function(y, x, D, cutoff = 0, tests = c("naive", "tks"), sm = 4.5,
                            nperm = 499, delta = NULL) {
  tests <- match.arg(tests, several.ok = TRUE)
  do_naive <- "naive" %in% tests
  do_tks   <- "tks" %in% tests
  x <- x - cutoff
  n <- length(y)
  w <- as.integer(x >= 0)

  # Shift
  wald <- fuzzy_wald(y, x, D, sm)
  delta_hat <- if (is.null(delta)) wald$delta_hat else delta

  # Adjusted outcome
  y_adj <- y - delta_hat * D
  h_cct <- rdrobust::rdbwselect(y_adj, x, bwselect = "mserd")$bws[1, 1]
  bw <- h_cct * n^(1/5 - 1/sm)
  xs <- ifelse(w == 0L, -x, x)

  # Complier score
  pre <- if (do_tks) fuzzy_tks_precompute(y_adj, x, w, D, h_cct) else NULL

  # Observed statistics
  K_naive <- if (do_naive) suppressWarnings(ks_stat(y_adj, xs, w, bw)) else NA_real_
  K_tks   <- if (do_tks) tks_stat(y_adj, xs, w, bw, pre) else NA_real_
  b_obs   <- balance_factor(xs, w, bw)
  if (!is.finite(b_obs)) stop("fuzzy_perm_test: balance factor not defined")

  # Permutation distribution: permute (y, x) against the fixed labels
  perm_naive <- perm_tks <- perm_b <- rep(NA_real_, nperm)
  for (j in seq_len(nperm)) {
    idx <- sample.int(n)
    yp <- y_adj[idx]; xp <- xs[idx]
    if (do_naive) perm_naive[j] <- suppressWarnings(ks_stat(yp, xp, w, bw))
    if (do_tks)   perm_tks[j]   <- tks_stat(yp, xp, w, bw, pre)
    perm_b[j] <- balance_factor(xp, w, bw)
  }

  pval <- function(perm, obs, ok) perm_pvalue(perm[ok], obs)
  ok_n <- is.finite(perm_naive); ok_t <- is.finite(perm_tks); ok_b <- is.finite(perm_b)

  out <- list(delta_hat = delta_hat, delta_wald = wald$delta_hat, pi_hat = wald$pi_hat,
              bw_delta = wald$bw, bw = bw, b_obs = b_obs,
              n_perm_ok = if (do_naive) sum(ok_n) else sum(ok_t))
  if (do_naive) {
    out$K_naive <- K_naive * b_obs
    out$p_naive <- pval(perm_naive * perm_b, K_naive * b_obs, ok_n & ok_b)
  }
  if (do_tks) {
    out$K_tks <- K_tks * b_obs
    out$p_tks <- pval(perm_tks * perm_b, K_tks * b_obs, ok_t & ok_b)
  }
  out
}
