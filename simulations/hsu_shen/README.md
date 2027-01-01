# Hsu and Shen (2019) test (HS)

The HS column of the simulations uses the authors' own functions, unmodified.
They are not distributed here. Take them from the replication package of

> Hsu, Y.-C. and Shen, S. (2019). Testing treatment effect heterogeneity in
> regression discontinuity designs. *Journal of Econometrics*, 208(2), 468-486.

and copy these four files from its `functions/` folder into
`simulations/hsu_shen/vendor/`:

    functions.R  RDHetero_Functions.R  rdbwselect.R  rdrobust.R

`simulations/size.R` and `simulations/power.R` add the HS column when the
files are there and skip it otherwise. Settings: Q = 10 intervals of the
covariate, 499 bootstrap draws, triangular kernel, bandwidth
h_CCT * n^(1/5 - 1/sm), 5% level.
