# Curves and uniform 95% bands for the figure of the Meyersson (2014)
# application, full sample, one sm: boundary CDFs, the transformed process
# with the TKS band, and the aligned CDF difference with the PKS band.
# A curve leaves its band when the test rejects at the 5% level. The seeds
# are those of run_meyersson_tests.R, so the p-values are the same.
#
# Usage: Rscript application/run_meyersson_bands.R [data=application/data/regdata0.csv]
#          [sm=4.5] [n_perm=499] [B_boot=499] [ncores=2]
# Writes application/results/meyersson_bands.rds, one list per outcome.

rd_hte_dir <- "."; source("R/load.R")
source("application/meyersson_setup.R")

data_file <- arg_value("data", "application/data/regdata0.csv")
sm     <- as.numeric(arg_value("sm", 4.5))
n_perm <- as.integer(arg_value("n_perm", 499))
B_boot <- as.integer(arg_value("B_boot", 499))
ncores <- as.integer(arg_value("ncores", 2))
alpha  <- 0.05

raw <- read_meyersson(data_file)

# Boundary CDFs, transformed process and TKS band, in CDF units
tks_band <- function(y, x, seed) {
  n <- length(y)
  w <- ifelse(x < cutoff, 0L, 1L)
  xs <- ifelse(w == 0L, -x, x)

  set.seed(seed)
  r <- rd_perm_test(y, x, cutoff, test = "tks", sm = sm, nperm = n_perm,
                    drop_failed = TRUE, keep_perm = TRUE)

  # Recentering
  y_re <- y
  y_re[w == 1] <- y[w == 1] - r$delta_hat

  # Transformed process
  f <- as.numeric(rd_cdf(y_re, xs, w, r$bw, r$pre$y_grid, cutoff)$f)
  a_n <- sqrt(n * r$bw * f / 2) * (24 / 5)^(-0.5)
  process <- tks_stat(y_re, xs, w, r$bw, r$pre, cutoff, process = TRUE) / a_n

  # Critical value
  ok <- is.finite(r$perm_T) & is.finite(r$perm_b)
  crit <- unname(quantile(r$perm_T[ok] * r$perm_b[ok], 1 - alpha))

  # Boundary CDFs of the outcome
  y_cdf <- seq(0, max(y[abs(xs) <= r$bw]), length.out = 300)
  cdf <- suppressWarnings(rd_cdf(y, xs, w, r$bw, y_cdf, cutoff))

  list(bw = r$bw, delta_hat = r$delta_hat, y_cdf = y_cdf, F0 = cdf$F0, F1 = cdf$F1,
       tks_grid = as.numeric(r$pre$y_grid), tks_process = process,
       tks_band = crit / (a_n * r$b_obs), p_tks = r$p_value)
}

# Aligned CDF difference and PKS band.
# Same random draws as pks_test(), keeping the bootstrap draws of K.
pks_band <- function(y, x, seed) {
  set.seed(seed)
  ctx  <- pks_context(y, x, cutoff, sm)
  ids0 <- which(ctx$w == 0); ids1 <- which(ctx$w == 1)
  n0 <- length(ids0); n1 <- length(ids1)

  # Observed sample
  base  <- ks_gap(ctx, ids0, ids1, refit = TRUE)
  fhat  <- boundary_density(ctx, ids1)
  diff0 <- ks_gap(ctx, ids0, ids1)$diff
  Kb <- rep(NA_real_, B_boot)
  for (b in seq_len(B_boot)) {
    c0 <- as.vector(rmultinom(1, n0, rep(1, n0)))
    c1 <- as.vector(rmultinom(1, n1, rep(1, n1)))
    tf <- ks_gap(ctx, ids0, ids1, c0, c1)
    ds <- jump_est(ctx, ids0, ids1, c0, c1)
    if (!is.null(tf) && is.finite(ds))
      Kb[b] <- ctx$scale * max(abs(tf$diff - diff0 + fhat * (ds - base$delta_r)))
  }
  Kb <- Kb[is.finite(Kb)]
  R_obs <- mean(Kb <= base$K)

  # Permuted samples
  Rm <- Km <- rep(NA_real_, n_perm)
  for (m in seq_len(n_perm)) {
    p1 <- sample.int(ctx$n, n1)
    r  <- prepivot(ctx, setdiff(seq_len(ctx$n), p1), p1, B_boot)
    if (!is.null(r)) { Rm[m] <- r$R; Km[m] <- r$K }
  }
  ok <- is.finite(Rm); Rm <- Rm[ok]; Km <- Km[ok]

  # Critical value: bootstrap quantile of K at the permutation quantile of R
  level <- unname(quantile(Rm, 1 - alpha, type = 1))
  crit  <- unname(quantile(Kb, level, type = 1))

  list(pks_grid = ctx$ygrid, pks_gap = base$diff, pks_band = crit / ctx$scale,
       p_pks = (1 + sum(Rm > R_obs | (Rm == R_obs & Km >= base$K))) / (length(Rm) + 1))
}

one_outcome <- function(o) {
  d <- raw[complete.cases(raw[, c(o, "iwm94")]), ]
  y <- d[[o]]; x <- d$iwm94
  seed <- full_sample_seed(o, sm)
  c(list(outcome = o, sm = sm, seed = seed, n_perm = n_perm, B_boot = B_boot),
    tks_band(y, x, seed), pks_band(y, x, seed))
}

bands <- parallel::mclapply(names(outcomes), one_outcome, mc.cores = ncores)
failed <- vapply(bands, function(b) !is.list(b), logical(1))
if (any(failed)) stop(as.character(bands[[which(failed)[1]]]))

dir.create("application/results", showWarnings = FALSE)
saveRDS(bands, "application/results/meyersson_bands.rds")
for (b in bands) cat(sprintf("%-14s bw = %.4f | TKS band %.4f, p = %.3f | PKS band %.4f, p = %.3f\n",
                             b$outcome, b$bw, b$tks_band, b$p_tks, b$pks_band, b$p_pks))
