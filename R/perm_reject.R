# Permutation p-value and randomized rejection rule (upper tail).
# perm = statistics on the permuted samples, obs = observed statistic.

perm_pvalue <- function(perm, obs) mean(c(perm, obs) >= obs)

# Randomized test, see Lehmann and Romano (2005), p. 633
perm_reject <- function(perm, obs, alpha = 0.05) {
  x <- sort(c(perm, obs))
  M <- length(x)
  cv <- x[M - floor(M * alpha)]
  a <- (M * alpha - sum(x > cv)) / sum(x == cv)
  as.numeric(obs > cv || (obs == cv && runif(1) <= a))
}
