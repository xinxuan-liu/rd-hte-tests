# Empirical application

Tests of treatment effect heterogeneity in the close-election design of
Meyersson (2014), "Islamic Rule and the Empowerment of the Poor and Pious",
*Econometrica* 82(1), 229-269. Running variable `iwm94` (Islamic winning margin
in the 1994 municipal election), outcomes `hischshr1520f` (high school share,
women 15-20) and `hwfshr1530f` (housewife share, women 15-30).

## Data

The data are not included. Download the replication package of the article
(`9878_data_and_programs.zip`, supplemental material on the Econometric Society
website), take `regdata0.dta` and save it as `application/data/regdata0.csv`:

```python
import pandas as pd
pd.read_stata("regdata0.dta").to_csv("application/data/regdata0.csv", index=False)
```

The `.dta` file stores single-precision numbers and this conversion writes them
with 8 significant digits. The results in the paper use this file. A conversion that
keeps more digits (for example `haven::read_dta` in R) changes the data in the
8th digit, and p-values may then differ slightly from those in the paper.

Every script takes `data=<path>` if the file is somewhere else.

## Hsu and Shen (2019) code

`run_meyersson_hsu_shen.R` needs `RDHetero_Functions.R` from the replication
code of Hsu and Shen (2019). Place it in `simulations/hsu_shen/vendor/`
(see `simulations/hsu_shen/`), or pass `vendor=<folder>`.

## Commands

Run from the repository root, in this order. The run scripts write to
`application/results/`, and the table and figure scripts read from there.

```sh
Rscript application/run_meyersson_tests.R        # full sample, TKS and PKS
Rscript application/run_meyersson_subgroups.R    # subgroups, Holm adjustment
Rscript application/run_meyersson_hsu_shen.R     # Hsu-Shen test
Rscript application/run_meyersson_bands.R        # curves and bands of the figure

Rscript application/make_table_meyersson_tests.R       # tables/tab_meyersson_two_outcomes.tex
Rscript application/make_table_meyersson_subgroups.R   # tables/tab_meyersson_housewife_split.tex,
                                                       # tables/tab_meyersson_education_split.tex
Rscript application/make_figure_meyersson.R            # figures/fig_meyersson_cdfs_tks_pks.pdf
```

The run scripts use 499 permutations and, for PKS, 499 bootstrap draws per
permutation (`n_perm=`, `B_boot=`), on all cores but one (`ncores=`). On a
12-core laptop the full-sample tests take about 4 minutes, the subgroups about
5, the bands about 3 and the Hsu-Shen test a few seconds.

## Files

| File | Content |
|---|---|
| `meyersson_setup.R` | settings shared by all scripts: outcomes, `sm` values, seeds, and the function that runs TKS and PKS on one sample |
| `run_meyersson_tests.R` | TKS and PKS, full sample, two outcomes, three bandwidths |
| `run_meyersson_subgroups.R` | the same by half of the literacy and religiosity splits |
| `run_meyersson_hsu_shen.R` | Hsu-Shen test with one covariate at a time |
| `run_meyersson_bands.R` | uniform 95% bands of TKS and PKS at `sm = 4.5` |
| `make_table_*.R`, `make_figure_meyersson.R` | tables and figure from `results/` |
