# TKS and PKS by subgroup in the Meyersson (2014) application.
#
# The municipalities are split at the median of the literacy share (litshrt)
# and at the median of the religious building share (relarshr00). The median
# is taken inside the pooled estimation window of each sm column; each half
# keeps all of its municipalities. The two halves of a split form one family
# for the Holm adjustment.
#
# Usage: Rscript application/run_meyersson_subgroups.R [data=application/data/regdata0.csv]
#          [n_perm=499] [B_boot=499] [ncores=<all but one>]
# Writes application/results/meyersson_subgroups.csv, one row per outcome,
# split, half and sm.

rd_hte_dir <- "."; source("R/load.R")
source("application/meyersson_setup.R")

data_file <- arg_value("data", "application/data/regdata0.csv")
n_perm <- as.integer(arg_value("n_perm", 499))
B_boot <- as.integer(arg_value("B_boot", 499))
ncores <- as.integer(arg_value("ncores", max(parallel::detectCores() - 1L, 1L)))

raw <- read_meyersson(data_file)
splits <- c("litshrt", "relarshr00")

# Sample and pooled MSE-optimal bandwidth of each outcome
samples <- lapply(names(outcomes), function(o) {
  d <- raw[complete.cases(raw[, c(o, "iwm94", "litshrt")]), c(o, "iwm94", splits)]
  names(d) <- c("y", "x", splits)
  list(d = d, h_pool = rdrobust::rdbwselect(d$y, d$x, bwselect = "mserd")$bws[1, 1])
})
names(samples) <- names(outcomes)

# Seeds of the stored results
seed_base <- 20261018L
cells <- expand.grid(sm = sm_values, group = c("above", "below"), split = splits,
                     outcome = names(outcomes), stringsAsFactors = FALSE)
cells$seed <- seed_base + rep(1:12, times = length(outcomes))

one_cell <- function(k) {
  cl <- cells[k, ]; s <- samples[[cl$outcome]]

  # Median inside the window of this column
  window <- s$h_pool * nrow(s$d)^(1/5 - 1/cl$sm)
  d <- s$d[!is.na(s$d[[cl$split]]), ]
  med <- median(d[[cl$split]][abs(d$x) <= window])

  # A municipality at the median belongs to neither half
  g <- if (cl$group == "above") d[d[[cl$split]] > med, ] else d[d[[cl$split]] < med, ]

  cbind(outcome = cl$outcome, split = cl$split, group = cl$group, sm = cl$sm,
        split_median = med, median_window = window,
        two_tests(g$y, g$x, cl$sm, cl$seed, n_perm, B_boot),
        avg_effect(g$y, g$x), stringsAsFactors = FALSE)
}

out <- run_cells(cells, one_cell, ncores)

# Holm adjustment over the two halves of the same outcome, split and sm
family <- interaction(out$outcome, out$split, out$sm, drop = TRUE)
out$p_tks_holm <- ave(out$p_tks, family, FUN = function(p) p.adjust(p, "holm"))
out$p_pks_holm <- ave(out$p_pks, family, FUN = function(p) p.adjust(p, "holm"))

dir.create("application/results", showWarnings = FALSE)
write.csv(out, "application/results/meyersson_subgroups.csv", row.names = FALSE)
print(out[, c("outcome", "split", "group", "sm", "n", "p_tks", "p_tks_holm", "p_pks", "p_pks_holm")],
      row.names = FALSE)
