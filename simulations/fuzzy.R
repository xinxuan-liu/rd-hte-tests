# Size of the Oracle, Naive, TKS and PKS tests in the fuzzy design
# (Fuzzy DGP 1-3).
#
#   Rscript simulations/fuzzy.R
#
# Writes simulations/results/fuzzy.csv: the rejection rate of each test by
# design, n and sm. The settings below are those of the paper. A full run is
# long; for a quick look, lower reps, nperm and nboot or shorten the grids.

rd_hte_dir <- "."
source("R/load_fuzzy.R")
source("simulations/dgp/dgp_fuzzy.R")

dgps   <- 1:3
ns     <- c(100, 200, 500, 1000, 2000)
sms    <- c(4.25, 4.50, 4.75)
delta  <- 1
reps   <- 1000
nperm  <- 499
nboot  <- 499
alpha  <- 0.05
cores  <- max(detectCores() - 1, 1)

# Rejections of all tests in replication r of one cell
one_rep <- function(r, dgp, n, sm) {
  draw <- function() { set.seed(r); dgp_fuzzy(n, dgp, delta) }
  na2  <- c(NA_real_, NA_real_)

  # Oracle: KS test with the true shift
  d <- draw()
  oracle <- tryCatch(fuzzy_perm_test(d$y, d$x, d$D, tests = "naive", sm = sm,
                                     nperm = nperm, delta = delta)$p_naive,
                     error = function(e) NA_real_)

  # Naive and TKS with the estimated shift, on the same permutations
  d <- draw()
  est <- tryCatch({
    out <- fuzzy_perm_test(d$y, d$x, d$D, sm = sm, nperm = nperm)
    c(out$p_naive, out$p_tks)
  }, error = function(e) na2)

  d <- draw()
  pks <- tryCatch(fuzzy_pks_test(d$y, d$x, d$D, sm = sm, B_perm = nperm,
                                 B_boot = nboot)$p_value,
                  error = function(e) NA_real_)

  as.numeric(c(oracle = oracle, naive = est[1], tks = est[2], pks = pks) <= alpha)
}

grid <- expand.grid(sm = sms, n = ns, dgp = dgps)[, c("dgp", "n", "sm")]
res  <- NULL
for (i in seq_len(nrow(grid))) {
  g <- grid[i, ]
  rej <- mclapply(seq_len(reps), one_rep, g$dgp, g$n, g$sm, mc.cores = cores)
  rej <- do.call(rbind, rej)
  colnames(rej) <- c("oracle", "naive", "tks", "pks")

  # Rejection rate over the replications on which the test is defined
  res <- rbind(res, cbind(g, t(colMeans(rej, na.rm = TRUE))))
  print(res[i, ], digits = 3, row.names = FALSE)
  dir.create("simulations/results", showWarnings = FALSE)
  write.csv(res, "simulations/results/fuzzy.csv", row.names = FALSE)
}
