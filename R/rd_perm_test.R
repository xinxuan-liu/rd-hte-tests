# Permutation test of H0: F1(y + delta) = F0(y) at the cutoff.
#
#   test  = "tks"    Khmaladze-transformed KS, delta estimated
#           "naive"  KS, delta estimated
#           "oracle" KS, delta known (pass it in `delta`)
#   sm    = undersmoothing parameter of the bandwidth rule
#   drop_failed = TRUE drops permuted samples on which the statistic is not
#           defined; FALSE stops.
#
# The statistic is scaled by the harmonic mean of the two group masses
# inside the bandwidth (balance_factor). Returns the observed statistic and
# the permutation p-value.

rd_perm_test <- function(y, x, cutoff = 0, test = c("tks", "naive", "oracle"),
                         sm = 4.5, nperm = 499, alpha = 0.05, delta = NULL,
                         drop_failed = FALSE, keep_perm = FALSE) {
  test <- match.arg(test)
  n <- length(y)
  x <- x - cutoff; cutoff <- 0
  w <- ifelse(x < cutoff, 0L, 1L)

  # Shift
  if (test == "oracle") {
    if (is.null(delta)) stop("rd_perm_test: the oracle test needs delta")
    delta_hat <- delta
  } else {
    delta_hat <- delta_est(y, x, cutoff, bw = bw_rule(y, x, sm))
  }

  # Recentering
  y_re <- y
  y_re[w == 1] <- y[w == 1] - delta_hat
  h_cct <- cct_bandwidth(y_re, x)
  bw <- h_cct * n^(1/5 - 1/sm)
  xs <- ifelse(w == 0L, -x, x)

  if (test == "tks") {
    pre <- tks_precompute(y_re, xs, w, cutoff, score_xbw = 3 * h_cct)
    stat_fn <- function(y_, x_) tks_stat(y_, x_, w, bw, pre, cutoff)
  } else {
    stat_fn <- function(y_, x_) suppressWarnings(ks_stat(y_, x_, w, bw, cutoff))
  }
  stat <- function(y_, x_) {
    out <- stat_fn(y_, x_)
    if (!is.finite(out)) stop("statistic not defined (too few units inside the bandwidth)")
    out
  }

  # Observed statistic
  T_obs <- stat(y_re, xs)
  b_obs <- balance_factor(xs, w, bw)

  # Permutation distribution: permute (y, x) against the fixed labels
  perm <- vapply(seq_len(nperm), function(j) {
    idx <- sample.int(n)
    Tj <- if (drop_failed) tryCatch(stat(y_re[idx], xs[idx]), error = function(e) NA_real_)
          else stat(y_re[idx], xs[idx])
    c(Tj, balance_factor(xs[idx], w, bw))
  }, numeric(2))
  ok <- is.finite(perm[1, ]) & is.finite(perm[2, ])
  if (!is.finite(b_obs) || !any(ok) || (!drop_failed && !all(ok))) stop("balance factor not defined")
  perm_hm <- perm[1, ok] * perm[2, ok]

  out <- list(T_obs = T_obs * b_obs, p_value = perm_pvalue(perm_hm, T_obs * b_obs),
              reject = perm_reject(perm_hm, T_obs * b_obs, alpha),
              delta_hat = as.numeric(delta_hat), bw = bw, n_perm_ok = sum(ok))
  if (keep_perm) { out$perm_T <- perm[1, ]; out$perm_b <- perm[2, ]; out$b_obs <- b_obs
                   if (test == "tks") out$pre <- pre }
  out
}
