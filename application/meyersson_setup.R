# Meyersson (2014) application: settings, data reader and the two tests on one sample.
# Sourced by the scripts in application/. The run scripts source R/load.R first.

cutoff    <- 0
sm_values <- c(4.25, 4.50, 4.75)
outcomes  <- c(hischshr1520f = "High school share, women 15--20",
               hwfshr1530f   = "Housewife share, women 15--30")

# Value of a key=value command-line argument
arg_value <- function(key, default) {
  args <- commandArgs(trailingOnly = TRUE)
  hit  <- grep(paste0("^", key, "="), args, value = TRUE)
  if (length(hit)) sub(paste0("^", key, "="), "", hit[1]) else default
}

# Seeds of the full-sample results in the paper
full_sample_seed <- function(outcome, sm) {
  first <- c(hischshr1520f = 20261020L, hwfshr1530f = 20261068L)
  unname(first[outcome]) + match(sm, sm_values) - 1L
}

read_meyersson <- function(path) {
  if (!file.exists(path)) stop("data file not found: ", path, " (see application/README.md)")
  read.csv(path)
}

# TKS and PKS on one sample, as one row.
# Each test starts its random stream at the same seed.
two_tests <- function(y, x, sm, seed, n_perm, B_boot) {
  set.seed(seed)
  tk <- rd_perm_test(y, x, cutoff, test = "tks", sm = sm, nperm = n_perm, drop_failed = TRUE)
  set.seed(seed)
  pk <- pks_test(y, x, cutoff, sm = sm, B_perm = n_perm, B_boot = B_boot)

  inw <- abs(x - cutoff) <= tk$bw
  data.frame(n = length(y), n1 = sum(x >= cutoff), seed = seed, n_perm = n_perm, B_boot = B_boot,
             bw = tk$bw, n_in_bw = sum(inw), n1_in_bw = sum(inw & x >= cutoff),
             delta_hat = tk$delta_hat,
             T_tks = tk$T_obs, p_tks = tk$p_value, n_perm_ok_tks = tk$n_perm_ok,
             R_pks = pk$R_obs, K_pks = pk$K_obs, p_pks = pk$p_value, n_perm_ok_pks = pk$n_perm_ok)
}

# Conventional local linear estimate of the average effect at the
# MSE-optimal bandwidth, with the robust bias-corrected p-value.
# See Calonico, Cattaneo and Titiunik (2014).
avg_effect <- function(y, x) {
  r <- rdrobust::rdrobust(y, x)
  data.frame(avg_effect = r$coef[1], avg_p = r$pv[3], h_mse = r$bws[1, 1], row.names = NULL)
}

# Run the cells in parallel and stack the rows
run_cells <- function(cells, one_cell, ncores) {
  res <- parallel::mclapply(seq_len(nrow(cells)), one_cell, mc.cores = ncores,
                            mc.preschedule = FALSE)
  bad <- vapply(res, function(r) !is.data.frame(r), logical(1))
  if (any(bad)) stop("cell ", which(bad)[1], " failed: ", as.character(res[[which(bad)[1]]]))
  do.call(rbind, res)
}
