# TKS and PKS on the full sample of Meyersson (2014), for the high school
# share and the housewife share and sm = 4.25, 4.50, 4.75.
#
# Usage: Rscript application/run_meyersson_tests.R [data=application/data/regdata0.csv]
#          [n_perm=499] [B_boot=499] [ncores=<all but one>]
# Writes application/results/meyersson_tests.csv, one row per outcome and sm.

rd_hte_dir <- "."; source("R/load.R")
source("application/meyersson_setup.R")

data_file <- arg_value("data", "application/data/regdata0.csv")
n_perm <- as.integer(arg_value("n_perm", 499))
B_boot <- as.integer(arg_value("B_boot", 499))
ncores <- as.integer(arg_value("ncores", max(parallel::detectCores() - 1L, 1L)))

raw <- read_meyersson(data_file)

cells <- expand.grid(sm = sm_values, outcome = names(outcomes), stringsAsFactors = FALSE)
cells$seed <- full_sample_seed(cells$outcome, cells$sm)

one_cell <- function(k) {
  o <- cells$outcome[k]
  d <- raw[complete.cases(raw[, c(o, "iwm94")]), ]
  y <- d[[o]]; x <- d$iwm94
  cbind(outcome = o, sm = cells$sm[k], two_tests(y, x, cells$sm[k], cells$seed[k], n_perm, B_boot),
        avg_effect(y, x), stringsAsFactors = FALSE)
}

out <- run_cells(cells, one_cell, ncores)
dir.create("application/results", showWarnings = FALSE)
write.csv(out, "application/results/meyersson_tests.csv", row.names = FALSE)
print(out[, c("outcome", "sm", "n", "bw", "delta_hat", "p_tks", "p_pks")], row.names = FALSE)
