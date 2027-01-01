# Hsu and Shen (2019) test of heterogeneity of the average effect along one
# covariate W, on the full sample of the Meyersson (2014) application.
#
# W is the literacy share, the religious building share (both replaced by
# their rank inside the window, Q = 10) or the district-centre indicator
# (Q = 2). The outcome is in percentage points. The test is computed with the
# published code of Hsu and Shen, RDHetero_Functions.R, read from `vendor`.
#
# Usage: Rscript application/run_meyersson_hsu_shen.R [data=application/data/regdata0.csv]
#          [vendor=simulations/hsu_shen/vendor] [nbs=499]
# Writes application/results/meyersson_hsu_shen.csv, one row per outcome, W and sm.

suppressPackageStartupMessages(library(rdrobust))
source("application/meyersson_setup.R")

data_file  <- arg_value("data", "application/data/regdata0.csv")
vendor_dir <- arg_value("vendor", "simulations/hsu_shen/vendor")
nbs <- as.integer(arg_value("nbs", 499))

hs_file <- file.path(vendor_dir, "RDHetero_Functions.R")
if (!file.exists(hs_file)) stop("Hsu-Shen code not found: ", hs_file, " (see application/README.md)")
hs <- new.env()
sys.source(hs_file, envir = hs)

raw <- read_meyersson(data_file)
covariates <- c("litshrt", "merkezi", "relarshr00")

# Seeds of the stored results
seed_first <- c(hischshr1520f = 20261039L, hwfshr1530f = 20261057L)
cells <- expand.grid(sm = sm_values, W = covariates, outcome = names(outcomes),
                     stringsAsFactors = FALSE)
cells$seed <- seed_first[cells$outcome] + rep(0:8, times = length(outcomes))

one_cell <- function(k) {
  cl <- cells[k, ]
  d <- raw[complete.cases(raw[, c(cl$outcome, "iwm94")]), ]
  y <- 100 * d[[cl$outcome]]; x <- d$iwm94; w_all <- d[[cl$W]]
  n <- length(y)

  # Bandwidth and window
  h <- rdbwselect(y, x, bwselect = "mserd")$bws[1, 1] * n^(1/5 - 1/cl$sm)
  keep <- abs(x) <= h & !is.na(w_all)
  wi <- w_all[keep]
  binary <- cl$W == "merkezi"
  if (!binary) wi <- rank(wi, ties.method = "average") / length(wi)
  Q <- if (binary) 2L else 10L

  set.seed(cl$seed)
  r <- hs$RDHeteroTest(y[keep], x[keep], wi, h, ctff = cutoff, nwgrid = Q, nbs = nbs,
                       kernel = "tria", t = 1)
  data.frame(outcome = cl$outcome, W = cl$W, sm = cl$sm, n = n, h = h, n_in = sum(keep),
             n1_in = sum(keep & x >= cutoff), Q = Q, nbs = nbs, seed = cl$seed,
             stat_hetero = r$stat_hetero, p_hetero = mean(r$stat_hetero_bs >= r$stat_hetero),
             stringsAsFactors = FALSE)
}

out <- do.call(rbind, lapply(seq_len(nrow(cells)), one_cell))
dir.create("application/results", showWarnings = FALSE)
write.csv(out, "application/results/meyersson_hsu_shen.csv", row.names = FALSE)
print(out[, c("outcome", "W", "sm", "h", "n_in", "stat_hetero", "p_hetero")], row.names = FALSE)
