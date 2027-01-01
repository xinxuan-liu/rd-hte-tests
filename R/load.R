# Source every file in R/. Set rd_hte_dir to the repository root first,
# or run from the repository root.
if (!exists("rd_hte_dir")) rd_hte_dir <- "."
suppressPackageStartupMessages({
  library(rdrobust); library(locfit); library(quantreg); library(parallel)
})
for (f in c("bandwidth.R", "local_linear.R", "perm_reject.R", "ks_stat.R",
            "tks_stat.R", "rd_perm_test.R", "pks_test.R"))
  source(file.path(rd_hte_dir, "R", f))
