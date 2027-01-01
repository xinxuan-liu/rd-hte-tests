# Main table of the Meyersson (2014) application: TKS, PKS and HS p-values
# for the two outcomes on the full sample, sm = 4.25, 4.50, 4.75.
#
# Usage: Rscript application/make_table_meyersson_tests.R
# Reads  application/results/meyersson_tests.csv and meyersson_hsu_shen.csv
# Writes application/tables/tab_meyersson_two_outcomes.tex

source("application/meyersson_setup.R")
d  <- read.csv("application/results/meyersson_tests.csv", stringsAsFactors = FALSE)
hs <- read.csv("application/results/meyersson_hsu_shen.csv", stringsAsFactors = FALSE)

covariates <- c(litshrt = "literacy share", relarshr00 = "religious building share",
                merkezi = "district centre")
same_sm <- function(a, b) abs(a - b) < 1e-9
f3  <- function(x) sprintf("%.3f", x)
sgn <- function(x) sprintf("%s%.3f", ifelse(x < 0, "$-$", ""), abs(x))
row <- function(lab, vals) sprintf("%s & %s \\\\", lab, paste(vals, collapse = " & "))

# Six values of a column of d, by outcome and sm
vals <- function(col) unlist(lapply(names(outcomes), function(o) sapply(sm_values, function(s) {
  r <- d[d$outcome == o & same_sm(d$sm, s), ]
  stopifnot(nrow(r) == 1)
  r[[col]]
})))
hs_vals <- function(W) unlist(lapply(names(outcomes), function(o) sapply(sm_values, function(s) {
  r <- hs[hs$outcome == o & hs$W == W & same_sm(hs$sm, s), ]
  stopifnot(nrow(r) == 1)
  r$p_hetero
})))

header <- c(
  sprintf("& \\multicolumn{3}{c}{%s} & \\multicolumn{3}{c}{%s} \\\\", outcomes[1], outcomes[2]),
  sprintf("& \\multicolumn{3}{c}{(\\texttt{%s})} & \\multicolumn{3}{c}{(\\texttt{%s})} \\\\",
          names(outcomes)[1], names(outcomes)[2]),
  "\\cmidrule(lr){2-4} \\cmidrule(lr){5-7}",
  "$sm$ & 4.25 & 4.50 & 4.75 & 4.25 & 4.50 & 4.75 \\\\", "\\midrule")

body <- c(
  row("TKS $p$-value", f3(vals("p_tks"))),
  row("PKS $p$-value", f3(vals("p_pks"))),
  "HS $p$-value, $W$ = & & & & & & \\\\",
  sapply(names(covariates), function(W) row(paste("\\quad", covariates[[W]]), f3(hs_vals(W)))),
  "\\midrule",
  row("Bandwidth $h$", f3(vals("bw"))),
  row("$n$ within $h$ (treated)", sprintf("%d (%d)", vals("n_in_bw"), vals("n1_in_bw"))),
  row("RD jump $\\hat\\delta$", sgn(vals("delta_hat"))))

# Notes
one <- function(col) vals(col)[c(1, 4)]
bench <- sprintf(paste(
  "The sample is the %s municipalities with the high school share and the %s with the housewife",
  "share and the running variable observed. For comparison, the conventional local linear estimate",
  "of the average effect with a triangular kernel at the MSE-optimal bandwidth (%s and %s), with the",
  "robust bias-corrected $p$-value of \\citet{calonico2014robust}, computed with \\texttt{rdrobust}",
  "without covariates, is %s ($p$ = %s) for the high school share and %s ($p$ = %s) for the",
  "housewife share."),
  format(one("n")[1], big.mark = ","), format(one("n")[2], big.mark = ","),
  f3(one("h_mse")[1]), f3(one("h_mse")[2]),
  sgn(one("avg_effect")[1]), f3(one("avg_p")[1]), sgn(one("avg_effect")[2]), f3(one("avg_p")[2]))

hs_note <- sprintf(paste(
  "HS is the test of \\citet{Hsu_Shen_2019} that the average effect at the cutoff is the same at",
  "every value of one covariate $W$: the literacy share (\\texttt{litshrt}), the religious building",
  "share (\\texttt{relarshr00}) or the district-centre indicator (\\texttt{merkezi}), one at a time;",
  "computed with the authors' published code at the same bandwidths ($Q = 10$ cubes of the ranked",
  "covariate, $Q = 2$ for the indicator; %d multiplier bootstrap draws; outcome in percentage",
  "points)."), hs$nbs[1])

notes <- sprintf(paste(
  "\\textit{Notes:} The running variable is \\texttt{iwm94}, the Islamic winning margin in the 1994",
  "municipal election, with treatment an Islamic victory; outcomes are from the 2000 census. The",
  "columns use the bandwidth rule $h = h_{\\mathrm{CCT}}\\, n^{1/5 - 1/sm}$ of",
  "Section~\\ref{sec:sim}, with $h_{\\mathrm{CCT}}$ the bandwidth of \\citet{calonico2014robust} and",
  "$sm$ the undersmoothing parameter. The rows above the rule report the $p$-values of the tests.",
  "TKS is the Khmaladze-transformed test of Section~\\ref{sec:main} and PKS the prepivoted test of",
  "Section~\\ref{sec:pks}; both reject in the upper tail, and their $p$-values are permutation",
  "$p$-values (TKS %d permutations; PKS %d permutations and %d bootstrap draws per permutation).",
  "%s The rows below the rule report the bandwidth $h$ of the column, the number of municipalities",
  "inside it with the number treated in parentheses, and $\\hat\\delta$, the local linear estimate",
  "of the jump at that bandwidth, which is the shift removed before testing. %s The corresponding",
  "estimates reported in \\citet{meyersson2014islamic} (Table II) are 0.032 (s.e.\\ 0.010) without",
  "covariates and 0.028 (s.e.\\ 0.007) with covariates and province fixed effects, both significant",
  "at the 1\\%% level, using the \\citet{Imbens_Kalyanaraman_2012} bandwidth of 0.24, a uniform",
  "kernel and standard errors clustered by province; for the housewife share the estimate with",
  "covariates and province fixed effects is $-$0.018 (s.e.\\ 0.010) (Table S.IV of the Supplemental",
  "Material)."),
  d$n_perm[1], d$n_perm[1], d$B_boot[1], hs_note, bench)

tex <- c("\\begin{table}[!htb]", "\\centering",
  paste0("\\caption{Distributional Tests of Treatment Effect Heterogeneity in the Meyersson (2014) ",
         "Application}"),
  "\\label{tab:meyersson_two_outcomes}", "\\small", "\\setlength{\\tabcolsep}{4pt}",
  "\\begin{tabular*}{\\textwidth}{@{\\extracolsep{\\fill}}lcccccc@{}}", "\\toprule",
  header, body, "\\bottomrule", "\\end{tabular*}", "\\vspace{0.4em}",
  "\\begin{minipage}{0.92\\textwidth}", "\\footnotesize", notes, "\\end{minipage}", "\\end{table}")

dir.create("application/tables", showWarnings = FALSE)
out_file <- "application/tables/tab_meyersson_two_outcomes.tex"
writeLines(tex, out_file)
cat("wrote", out_file, "\n")
