# Figure 1: a constant shift against a change of shape with the same mean
# effect, and the aligned CDF difference F1(y + delta) - F0(y) in each case.
#
# Usage, from the repository root:
#   Rscript figures/stylized_cdf.R [out=figures/stylized_cdf.pdf]

args <- commandArgs(trailingOnly = TRUE)
out <- sub("^out=", "", grep("^out=", args, value = TRUE))
if (!length(out)) out <- "figures/stylized_cdf.pdf"

y  <- seq(-4, 6, length.out = 2500)
dy <- y[2] - y[1]
delta <- 0.5

# Untreated density: a two-component normal mixture
f0 <- 0.7 * dnorm(y, 0.0, 1.0) + 0.3 * dnorm(y, 2.0, 0.7)

# Treated density under the null: the same mixture shifted by delta
f1A <- 0.7 * dnorm(y, 0.0 + delta, 1.0) + 0.3 * dnorm(y, 2.0 + delta, 0.7)

# Treated density under the alternative: another mixture with the same mean
mu1 <- 0.7 * 0.0 + 0.3 * 2.0 + delta
wB  <- c(0.4, 0.6)
gap <- 2.4
m1  <- mu1 - wB[2] * gap
f1B <- wB[1] * dnorm(y, m1, 1.35) + wB[2] * dnorm(y, m1 + gap, 0.55)

F0  <- cumsum(f0)  * dy
F1A <- cumsum(f1A) * dy
F1B <- cumsum(f1B) * dy

# Aligned difference F1(y + delta) - F0(y)
aligned <- function(F1) approx(y, F1, xout = y + delta, rule = 2, ties = "ordered")$y - F0
D_A <- aligned(F1A)
D_B <- aligned(F1B)
diff_ylim <- range(c(D_A, D_B)) * 1.15

cdf_panel <- function(F1, title, label) {
  plot(y, F0, type = "l", lwd = 2.5, xlab = "Outcome y",
       ylab = "Cumulative distribution", main = title)
  lines(y, F1, lwd = 2.5, lty = 2)
  legend("topleft", legend = c("Control", "Treated"), lty = c(1, 2), lwd = 2.5,
         bty = "n", cex = 1.05)
  mtext(label, side = 3, line = -1.3, cex = 0.9)
}
diff_panel <- function(D, title, label) {
  plot(y, D, type = "l", lwd = 2.5, xlab = "Outcome y",
       ylab = expression(F[1](y + delta) - F[0](y)), main = title, ylim = diff_ylim)
  abline(h = 0, lty = 3, col = "gray40")
  mtext(label, side = 3, line = -1.3, cex = 0.9)
}

pdf(out, width = 10, height = 7.5)
par(mfrow = c(2, 2), mar = c(4.5, 5, 3.5, 1.5), cex.lab = 1.15, cex.axis = 1.0, cex.main = 1.2)
cdf_panel(F1A, "Panel A: Constant shift (null)", bquote("Mean shift" ~ delta == .(delta)))
cdf_panel(F1B, "Panel B: Reshaping (alternative)",
          bquote("Mean shift" ~ delta == .(delta) ~ "(ATE identical)"))
diff_panel(D_A, "Panel C: Aligned CDF diff (null)", "Flat at zero under constant shift")
diff_panel(D_B, "Panel D: Aligned CDF diff (alternative)",
           "Systematic deviation indicates distributional HTE")
invisible(dev.off())
cat("wrote", out, "\n")
