# Subgroup tables of the Meyersson (2014) application: TKS and PKS p-values
# with their Holm-adjusted values, by half of the literacy split and of the
# religiosity split, sm = 4.25, 4.50, 4.75. One table per outcome.
#
# Usage: Rscript application/make_table_meyersson_subgroups.R
# Reads  application/results/meyersson_subgroups.csv
# Writes application/tables/tab_meyersson_housewife_split.tex
#        application/tables/tab_meyersson_education_split.tex

source("application/meyersson_setup.R")
all_cells <- read.csv("application/results/meyersson_subgroups.csv", stringsAsFactors = FALSE)

f3   <- function(x) sprintf("%.3f", x)
f4   <- function(x) sprintf("%.4f", x)
sgn  <- function(x) sprintf("%s%.3f", ifelse(x < 0, "$-$", ""), abs(x))
big  <- function(x) trimws(format(x, big.mark = ","))
and3 <- function(x) sprintf("%s, %s and %s", x[1], x[2], x[3])

make_table <- function(outcome, caption, label, out_file) {
  d <- all_cells[all_cells$outcome == outcome, ]

  # Three sm values of a column for one half of one split
  pick <- function(v, g, col) sapply(sm_values, function(s) {
    r <- d[d$split == v & d$group == g & abs(d$sm - s) < 1e-9, ]
    stopifnot(nrow(r) == 1)
    r[[col]]
  })
  rowv <- function(lab, v, gl, gr, fn)
    sprintf("%s & %s \\\\", lab, paste(c(fn(v, gl), fn(v, gr)), collapse = " & "))

  panel <- function(title, v, gl, gr, hl, hr) c(
    sprintf("\\multicolumn{7}{@{}l}{\\textit{%s}} \\\\[2pt]", title),
    sprintf("& \\multicolumn{3}{c}{%s} & \\multicolumn{3}{c}{%s} \\\\", hl, hr),
    "\\cmidrule(lr){2-4} \\cmidrule(lr){5-7}",
    "$sm$ & 4.25 & 4.50 & 4.75 & 4.25 & 4.50 & 4.75 \\\\", "\\midrule",
    rowv("TKS $p$-value", v, gl, gr, function(v, g) f3(pick(v, g, "p_tks"))),
    rowv("TKS $p$-value, Holm-adjusted", v, gl, gr, function(v, g) f3(pick(v, g, "p_tks_holm"))),
    rowv("PKS $p$-value", v, gl, gr, function(v, g) f3(pick(v, g, "p_pks"))),
    rowv("PKS $p$-value, Holm-adjusted", v, gl, gr, function(v, g) f3(pick(v, g, "p_pks_holm"))),
    "\\midrule",
    rowv("Group size $n$", v, gl, gr, function(v, g) big(pick(v, g, "n"))),
    rowv("Bandwidth $h$", v, gl, gr, function(v, g) f3(pick(v, g, "bw"))),
    rowv("$n$ within $h$ (treated)", v, gl, gr,
         function(v, g) sprintf("%d (%d)", pick(v, g, "n_in_bw"), pick(v, g, "n1_in_bw"))),
    rowv("RD jump $\\hat\\delta$", v, gl, gr, function(v, g) sgn(pick(v, g, "delta_hat"))))

  # Notes
  windows <- and3(f3(pick("litshrt", "below", "median_window")))
  medians <- sprintf("(literacy share %s; religious building share %s)",
                     and3(f4(pick("litshrt", "below", "split_median"))),
                     and3(f4(pick("relarshr00", "below", "split_median"))))
  ae <- function(v, g) sprintf("%s ($p$ = %s)", sgn(pick(v, g, "avg_effect")[2]),
                               f3(pick(v, g, "avg_p")[2]))
  closing <- paste(
    "The rows below the rule report the group size, the bandwidth $h$ of the column, the number of",
    "municipalities inside it with the number treated in parentheses, and the local linear estimate",
    "of the jump at that bandwidth. The conventional local linear estimate of the average effect by",
    "group, defined as in Table~\\ref{tab:meyersson_two_outcomes} and computed for the groups of the",
    sprintf("$sm$ = 4.50 column, is %s for the poorer half, %s for the richer, %s for the more pious",
            ae("litshrt", "below"), ae("litshrt", "above"), ae("relarshr00", "above")),
    sprintf("and %s for the less pious.", ae("relarshr00", "below")))

  notes <- if (outcome == "hwfshr1530f") paste(
    "\\textit{Notes:} Outcome \\texttt{hwfshr1530f}, the housewife share of women aged 15--30.",
    "Following Table~V of \\citet{meyersson2014islamic}, the municipalities are split at the median",
    "of the literacy share (\\texttt{litshrt}, the poverty proxy of that paper, a lower share meaning",
    "a poorer municipality) and at the median of the religious building share (\\texttt{relarshr00},",
    "its piety proxy). The median of each variable is taken among the municipalities inside the",
    "estimation window of the corresponding column of Table~\\ref{tab:meyersson_two_outcomes},",
    sprintf("$|$\\texttt{iwm94}$| \\le$ %s for $sm$ = 4.25, 4.50 and 4.75 %s,", windows, medians),
    "so the groups differ across columns. Each group keeps all of its municipalities and the",
    "bandwidth is selected on the group's sample. A municipality exactly at the median belongs to",
    "neither half. The rows above the rule report the $p$-values of TKS and PKS, computed as in",
    "Table~\\ref{tab:meyersson_two_outcomes}, and their Holm-adjusted values",
    "\\citep{holm1979simple}. Within each split and column the two halves form one family of two",
    "hypotheses, so the adjustment doubles the smaller $p$-value of the pair (at most 1) and sets the",
    "larger to the maximum of itself and the doubled smaller value.", closing)
  else paste(
    sprintf("\\textit{Notes:} Outcome \\texttt{%s}, the %s.", outcome, tolower(caption)),
    "Groups formed as in Table~\\ref{tab:meyersson_housewife_split}, with the median of each variable",
    "taken among the municipalities inside the estimation window of the corresponding column of",
    "Table~\\ref{tab:meyersson_two_outcomes} for this outcome,",
    sprintf("$|$\\texttt{iwm94}$| \\le$ %s for $sm$ = 4.25, 4.50 and 4.75 %s.", windows, medians),
    "Tests, bandwidth rule, permutation settings and the Holm adjustment as in",
    "Table~\\ref{tab:meyersson_housewife_split}.", closing)

  tex <- c("\\begin{table}[!htb]", "\\centering",
    sprintf("\\caption{%s: Distributional Tests by Baseline Literacy and Religiosity}", caption),
    sprintf("\\label{%s}", label), "\\small", "\\setlength{\\tabcolsep}{4pt}",
    "\\begin{tabular*}{\\textwidth}{@{\\extracolsep{\\fill}}lcccccc@{}}", "\\toprule",
    panel("Panel A. Split at the median literacy share (poverty proxy)", "litshrt",
          "below", "above", "Below median (poorer)", "Above median (richer)"),
    "\\midrule",
    panel("Panel B. Split at the median religious building share (piety proxy)", "relarshr00",
          "above", "below", "Above median (more pious)", "Below median (less pious)"),
    "\\bottomrule", "\\end{tabular*}", "\\vspace{0.4em}", "\\begin{minipage}{0.92\\textwidth}",
    "\\footnotesize", notes, "\\end{minipage}", "\\end{table}")
  writeLines(tex, out_file)
  cat("wrote", out_file, "\n")
}

dir.create("application/tables", showWarnings = FALSE)
make_table("hwfshr1530f", "Housewife Share of Women Aged 15--30", "tab:meyersson_housewife_split",
           "application/tables/tab_meyersson_housewife_split.tex")
make_table("hischshr1520f", "High School Share of Women Aged 15--20",
           "tab:meyersson_education_split",
           "application/tables/tab_meyersson_education_split.tex")
