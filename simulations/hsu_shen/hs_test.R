# Heterogeneity test of Hsu and Shen (2019) (HS) on one sample.
# The test itself, RDHeteroTest, comes from the authors' replication files,
# which are not distributed here (see README.md in this folder).

hs_vendor <- "simulations/hsu_shen/vendor"
hs_files  <- c("functions.R", "RDHetero_Functions.R", "rdbwselect.R", "rdrobust.R")
use_hs    <- all(file.exists(file.path(hs_vendor, hs_files)))
if (use_hs) for (f in hs_files) source(file.path(hs_vendor, f))

# Rejection (0/1) at the 5% level.
# w = covariate, Q = number of intervals of the covariate, nbs = bootstrap draws
hs_reject <- function(y, x, w, sm, nbs = 499, Q = 10) {
  keep <- x != 0
  y <- y[keep]; x <- x[keep]; w <- w[keep]
  n <- length(y)

  # Bandwidth
  h_cct <- rdrobust::rdbwselect(y, x, bwselect = "mserd")$bws[1, 1]
  bw <- unname(h_cct) * n^(1 / 5 - 1 / sm)

  # Units inside the bandwidth
  inb <- abs(x) <= bw
  if (sum(inb & x < 0) < 2 || sum(inb & x > 0) < 2) stop("too few units inside the bandwidth")

  out <- RDHeteroTest(y = y[inb], x = x[inb], w = w[inb], bw = bw, ctff = 0,
                      nwgrid = Q, nbs = nbs, kernel = "tria", t = 1)

  # Critical value
  crit <- quantile(out$stat_hetero_bs, 0.95, na.rm = TRUE, names = FALSE)
  as.integer(isTRUE(out$stat_hetero > crit))
}
