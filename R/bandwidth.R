# Bandwidths.

# MSE-optimal bandwidth of Calonico, Cattaneo and Titiunik (2014)
cct_bandwidth <- function(y, x) rdrobust::rdbwselect(y, x, bwselect = "mserd")$bws[1, 1]

# Undersmoothed bandwidth of Shen and Zhang (2016): h_CCT * n^(1/5 - 1/sm)
bw_rule <- function(y, x, sm) cct_bandwidth(y, x) * length(y)^(1/5 - 1/sm)
