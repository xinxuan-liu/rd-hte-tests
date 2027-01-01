# Source the core and the fuzzy-design files. Set rd_hte_dir to the
# repository root first, or run from the repository root.
if (!exists("rd_hte_dir")) rd_hte_dir <- "."
source(file.path(rd_hte_dir, "R", "load.R"))
if (!requireNamespace("KernSmooth", quietly = TRUE)) stop("package KernSmooth is needed")
for (f in c("fuzzy_wald.R", "fuzzy_tks_score.R", "fuzzy_perm_test.R", "fuzzy_pks_test.R"))
  source(file.path(rd_hte_dir, "R", f))
