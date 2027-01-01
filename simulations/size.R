# Size of the Oracle, Naive, TKS, PKS and HS tests (DGP 1-3).
#
#   Rscript simulations/size.R
#
# Writes simulations/results/size.csv: the rejection rate of each test by
# design, n and sm. The settings below are those of the paper. A full run is
# long (PKS draws nperm * nboot samples per replication); for a quick look,
# lower reps, nperm and nboot or shorten the grids.

rd_hte_dir <- "."
source("R/load.R")
source("simulations/dgp/dgp_size.R")
source("simulations/hsu_shen/hs_test.R")

dgps   <- 1:3
errors <- c("t5", "normal")
ns     <- c(100, 200, 500, 1000, 2000)
sms    <- c(4.25, 4.50, 4.75)
delta  <- 1
reps   <- 1000
nperm  <- 499
nboot  <- 499
alpha  <- 0.05
cores  <- max(detectCores() - 1, 1)

# Rejections of all tests in replication r of one cell
one_rep <- function(r, dgp, error, n, sm) {
  draw <- function(seed) { set.seed(seed); dgp_size(n, dgp, error, delta) }
  rej  <- function(expr) tryCatch(as.numeric(expr <= alpha), error = function(e) NA_real_)

  # Seeds of the stored results
  s <- 20260919 + 1e6 * delta + r

  d <- draw(s)
  oracle <- rej(rd_perm_test(d$y, d$x, test = "oracle", sm = sm, nperm = nperm,
                             delta = delta)$p_value)
  d <- draw(s)
  naive <- rej(rd_perm_test(d$y, d$x, test = "naive", sm = sm, nperm = nperm)$p_value)
  d <- draw(s)
  tks <- rej(rd_perm_test(d$y, d$x, test = "tks", sm = sm, nperm = nperm)$p_value)
  d <- draw(r)
  pks <- rej(pks_test(d$y, d$x, sm = sm, B_perm = nperm, B_boot = nboot)$p_value)

  out <- c(oracle = oracle, naive = naive, tks = tks, pks = pks)
  if (use_hs) {
    d <- draw(s)
    out["hs"] <- tryCatch(hs_reject(d$y, d$x, d$W, sm, nboot), error = function(e) NA_real_)
  }
  out
}

grid <- expand.grid(sm = sms, n = ns, error = errors, dgp = dgps, stringsAsFactors = FALSE)
grid <- grid[, c("dgp", "error", "n", "sm")]
res  <- NULL
for (i in seq_len(nrow(grid))) {
  g <- grid[i, ]
  rej <- mclapply(seq_len(reps), one_rep, g$dgp, g$error, g$n, g$sm, mc.cores = cores)
  rej <- do.call(rbind, rej)

  # Rejection rate over the replications on which the test is defined
  res <- rbind(res, cbind(g, t(colMeans(rej, na.rm = TRUE))))
  print(res[i, ], digits = 3, row.names = FALSE)
  dir.create("simulations/results", showWarnings = FALSE)
  write.csv(res, "simulations/results/size.csv", row.names = FALSE)
}
