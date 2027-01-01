# Example: both tests on one simulated sample.
# Rscript example.R

rd_hte_dir <- "."
source("R/load.R")

set.seed(1)
n <- 1000
x <- runif(n, -1, 1)
d <- as.numeric(x >= 0)

# Constant treatment effect: the null holds
y0 <- 0.5 * x - 0.4 * x^2 + rnorm(n)
y  <- y0 + 1 * d

tks <- rd_perm_test(y, x, cutoff = 0, test = "tks", sm = 4.5, nperm = 199)
pks <- pks_test(y, x, cutoff = 0, sm = 4.5, B_perm = 199, B_boot = 199)
cat(sprintf("null:        TKS p = %.3f, PKS p = %.3f\n", tks$p_value, pks$p_value))

# Effect of 6 for one unit in five, 1 otherwise: the null fails
y <- y0 + ifelse(runif(n) < 0.2, 6, 1) * d

tks <- rd_perm_test(y, x, cutoff = 0, test = "tks", sm = 4.5, nperm = 199)
pks <- pks_test(y, x, cutoff = 0, sm = 4.5, B_perm = 199, B_boot = 199)
cat(sprintf("alternative: TKS p = %.3f, PKS p = %.3f\n", tks$p_value, pks$p_value))
