# Figure of the Meyersson (2014) application, three rows by outcome:
# boundary CDFs, transformed process with the TKS band, aligned CDF
# difference with the PKS band. Rows 2 and 3 share one vertical scale.
#
# Usage: Rscript application/make_figure_meyersson.R
# Reads  application/results/meyersson_bands.rds (run_meyersson_bands.R)
# Writes application/figures/fig_meyersson_cdfs_tks_pks.pdf

P <- readRDS("application/results/meyersson_bands.rds")
stopifnot(length(P) == 2)

col_treated <- "#B2182B"; col_band <- "grey45"
titles <- c("A. High school share, women 15-20", "B. Housewife share, women 15-30")
panel_title <- function(txt) title(main = txt, adj = 0, font.main = 1, cex.main = 1.05)

# Curve with its band
band_panel <- function(grid, curve, band, ylim, ylab, main, legend_text) {
  plot(grid, curve, type = "n", ylim = ylim, xlab = "Outcome y", ylab = ylab, main = "")
  panel_title(main)
  abline(h = c(-band, band), lty = 2, col = col_band, lwd = 1.2)
  abline(h = 0, lty = 3, col = "grey60")
  lines(grid, curve, lwd = 2.2)
  if (!is.null(legend_text))
    legend("bottomright", bty = "n", cex = 0.9, lwd = c(2.2, 1.2), lty = c(1, 2),
           col = c("black", col_band), legend = legend_text)
}

draw <- function() {
  par(mfrow = c(3, 2), mar = c(3.8, 4.4, 2.4, 1.2), mgp = c(2.3, 0.6, 0), cex.axis = 0.9,
      cex.lab = 1, las = 1, tcl = -0.3, bty = "l")

  # Boundary CDFs
  for (k in 1:2) {
    p <- P[[k]]
    plot(p$y_cdf, p$F0, type = "l", lwd = 2, ylim = c(0, 1), xlab = "Outcome y",
         ylab = "Cumulative distribution at the cutoff", main = "")
    panel_title(titles[k])
    lines(p$y_cdf, p$F1, lwd = 2, col = col_treated, lty = 2)
    if (k == 1)
      legend("bottomright", bty = "n", lwd = 2, lty = c(1, 2), col = c("black", col_treated),
             cex = 0.95, legend = c(expression(paste("Control  ", hat(F)[0])),
                                    expression(paste("Treated  ", hat(F)[1]))))
  }

  # Common scale of rows 2 and 3, with room for the legends
  yl <- range(unlist(lapply(P, function(p)
    c(p$tks_process, p$tks_band, -p$tks_band, p$pks_gap, p$pks_band, -p$pks_band))))
  yl <- yl + c(-0.15, 0.05) * diff(yl)

  # Transformed process and TKS band
  for (k in 1:2) {
    p <- P[[k]]
    band_panel(p$tks_grid, p$tks_process, p$tks_band, yl, "Transformed process",
               c("C. Transformed process", "D. Transformed process")[k],
               if (k == 1) c("transformed process", "uniform 95% TKS band"))
  }

  # Aligned difference and PKS band
  for (k in 1:2) {
    p <- P[[k]]
    band_panel(p$pks_grid, p$pks_gap, p$pks_band, yl,
               expression(hat(F)[1](y + hat(delta)) - hat(F)[0](y)),
               c("E. Aligned CDF difference", "F. Aligned CDF difference")[k],
               if (k == 1) c("aligned difference", "uniform 95% PKS band"))
  }
}

dir.create("application/figures", showWarnings = FALSE)
out_file <- "application/figures/fig_meyersson_cdfs_tks_pks.pdf"
pdf(out_file, width = 10, height = 10.2, useDingbats = FALSE); draw(); invisible(dev.off())
cat("wrote", out_file, "\n")
