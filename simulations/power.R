# Power of the Oracle, TKS, PKS and HS tests (DGP 4-6).
#
#   Rscript simulations/power.R
#
# Writes simulations/results/power.csv: the rejection rate of each test by
# design, n and sm. The settings below are those of the paper. A full run is
# long; for a quick look, lower reps, nperm and nboot or shorten the grids.

rd_hte_dir <- "."
source("R/load.R")
source("simulations/dgp/dgp_power.R")
source("simulations/hsu_shen/hs_test.R")

dgps   <- 4:6
ns     <- c(100, 200, 500, 1000, 2000)
sms    <- c(4.25, 4.50, 4.75)
reps   <- 1000
nperm  <- 499
nboot  <- 499
alpha  <- 0.05
cores  <- max(detectCores() - 1, 1)

# Rejections of all tests in replication r of one cell
one_rep <- function(r, dgp, n, sm) {
  rej <- function(expr) tryCatch(as.numeric(expr <= alpha), error = function(e) NA_real_)

  # Seed of the stored results
  s <- 20260930 + r
  draw <- function() { set.seed(s); dgp_power(n, dgp) }

  # The Oracle recenters by the mean effect at the cutoff
  d <- draw()
  oracle <- rej(rd_perm_test(d$y, d$x, test = "oracle", sm = sm, nperm = nperm,
                             delta = power_delta(dgp))$p_value)
  d <- draw()
  tks <- rej(rd_perm_test(d$y, d$x, test = "tks", sm = sm, nperm = nperm)$p_value)
  d <- draw()
  pks <- rej(pks_test(d$y, d$x, sm = sm, B_perm = nperm, B_boot = nboot)$p_value)

  out <- c(oracle = oracle, tks = tks, pks = pks)
  if (use_hs) {
    d <- draw()
    out["hs"] <- tryCatch(hs_reject(d$y, d$x, d$W, sm, nboot), error = function(e) NA_real_)
  }
  out
}

grid <- expand.grid(sm = sms, n = ns, dgp = dgps)[, c("dgp", "n", "sm")]
res  <- NULL
for (i in seq_len(nrow(grid))) {
  g <- grid[i, ]
  rej <- mclapply(seq_len(reps), one_rep, g$dgp, g$n, g$sm, mc.cores = cores)
  rej <- do.call(rbind, rej)

  # Rejection rate over the replications on which the test is defined
  res <- rbind(res, cbind(g, t(colMeans(rej, na.rm = TRUE))))
  print(res[i, ], digits = 3, row.names = FALSE)
  dir.create("simulations/results", showWarnings = FALSE)
  write.csv(res, "simulations/results/power.csv", row.names = FALSE)
}
