# rd-hte-tests

R code for "Beyond the Average and the Observed: Distributional Tests of
Treatment Effect Heterogeneity in Regression Discontinuity Designs"
(Xinxuan Liu).

The null hypothesis is that the treatment shifts the outcome distribution at
the cutoff by a constant: F1(y + delta) = F0(y) for all y. Two permutation
tests are provided, both valid when delta is estimated.

1. **TKS**, `rd_perm_test()`: the two-sample Kolmogorov-Smirnov statistic
   after a Khmaladze martingale transformation.
2. **PKS**, `pks_test()`: the Kolmogorov-Smirnov statistic prepivoted by a
   bootstrap inside each permutation.

`fuzzy_perm_test()` and `fuzzy_pks_test()` are the same tests for fuzzy
designs, computed on the adjusted outcome Y - delta * D.

## Setup

R with the packages `rdrobust`, `locfit`, `quantreg` and `KernSmooth`.
Scripts are run from the repository root.

## Usage

```r
source("R/load.R")
tks <- rd_perm_test(y, x, cutoff = 0, test = "tks", sm = 4.5, nperm = 499)
pks <- pks_test(y, x, cutoff = 0, sm = 4.5, B_perm = 499, B_boot = 499)
tks$p_value; pks$p_value
```

`y` is the outcome, `x` the running variable, and `sm` the undersmoothing
parameter of the bandwidth h_CCT * n^(1/5 - 1/sm). `example.R` runs both tests
on a simulated sample in about 20 seconds. For a fuzzy design, source
`R/load_fuzzy.R` and pass the treatment indicator `D`.

## Contents

| Folder | Content |
|---|---|
| `R/` | the tests, one file per step |
| `simulations/dgp/` | data generating processes: `dgp_size.R`, `dgp_power.R`, `dgp_fuzzy.R` |
| `simulations/size.R`, `power.R`, `fuzzy.R` | the three Monte Carlo studies, one script each |
| `simulations/hsu_shen/` | the Hsu and Shen (2019) test used for comparison |
| `application/` | Meyersson (2014) application |
| `figures/` | stylized figure of the introduction |

## Simulations

```sh
Rscript simulations/size.R     # DGP 1-3, writes simulations/results/size.csv
Rscript simulations/power.R    # DGP 4-6, writes simulations/results/power.csv
Rscript simulations/fuzzy.R    # fuzzy DGP 1-3, writes simulations/results/fuzzy.csv
```

Each script lists its settings at the top (designs, sample sizes, `sm`,
replications, permutations, bootstrap draws) and loops over the cells, using
all cores but one. The defaults are the settings of the paper: 1,000
replications, 499 permutations and 499 bootstrap draws per permutation for
PKS. That is a long run; lower `reps`, `nperm` and `nboot` or shorten the
grids for a quick look.

## Application

The scripts in `application/` run the tests on the data of Meyersson (2014)
and build the tables and the figure of the paper. See `application/README.md`
for the data and the commands. `figures/stylized_cdf.R` draws the figure of
the introduction.

The Hsu and Shen (2019) functions and the Meyersson (2014) data are not
distributed here. See `simulations/hsu_shen/README.md` and
`application/README.md`.
