# From the repository root: Rscript Simulation/identification_gap_theory.R
args <- commandArgs(trailingOnly = TRUE)
output <- if (length(args)) args[1] else
  "Simulation/output_identification_gap/identification_gap_theory.pdf"

dir.create(dirname(output), recursive = TRUE, showWarnings = FALSE)

# Known unit loading, centered score with sum of squares n, unit error variance.
n <- seq.int(20, 2000)
gap_squared <- 0.2^2
projection_error <- 1 / n
full_error <- projection_error + gap_squared

pdf(output, width = 3.2, height = 2.1, useDingbats = FALSE)
par(mar = c(3.0, 3.6, 0.45, 0.45), mgp = c(1.8, 0.48, 0),
    tcl = -0.22)
plot(n, full_error, type = "n", log = "x", xaxt = "n", las = 1, bty = "l",
     xlab = "Sample size", ylab = "Expected squared error",
     ylim = c(0, 0.105), cex.axis = 0.75, cex.lab = 0.85)
axis(1, at = c(20, 50, 100, 250, 500, 1000, 2000), cex.axis = 0.73)
abline(h = gap_squared, col = "grey38", lty = 3)
lines(n, full_error, col = "#A0471E", lwd = 1.75)
lines(n, projection_error, col = "#245DA5", lwd = 1.75, lty = 2)
text(1700, gap_squared - 0.008, "Identification gap squared",
     adj = 1, col = "grey30", cex = 0.72)
legend("topright", c("Full structural effect", "Instrument-aligned projection"),
       col = c("#A0471E", "#245DA5"), lty = c(1, 2), lwd = 1.75,
       cex = 0.72, bty = "n")
invisible(dev.off())
