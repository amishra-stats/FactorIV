# Run from the repository root. Optional arguments: results directory, output directory, metric.
args <- commandArgs(TRUE)
root <- if (length(args)) args[1L] else Sys.getenv("FACTORIV_RESULTS_DIR", "Simulation/output_benchmark")
out <- if (length(args) >= 2L) args[2L] else file.path(root, "plots")
metric <- if (length(args) >= 3L) match.arg(args[3L], c("spearman", "pearson")) else "spearman"
stem <- if (metric == "pearson") "feature_correlations" else "feature_rankings"
axis_label <- if (metric == "pearson") "Pearson correlation" else "Spearman rank correlation"
dir.create(out, recursive = TRUE, showWarnings = FALSE)

scores <- list()
for (folder in c("Linear", "NB")) {
  for (seed in 123:132) {
    a <- readRDS(file.path(root, folder, sprintf("seed_%03d.rds", seed)))$associations
    stopifnot("factor_iv_alpha" %in% names(a), all(a$seed == seed))
    for (g in split(a, list(a$endogeneity, a$alignment), drop = TRUE)) {
      stopifnot(nrow(g) == 100L, length(unique(g$feature)) == 100L)
      keep <- is.finite(g$factor_iv_alpha) & is.finite(g$estimate) & is.finite(g$projection_truth)
      rho <- function(x, selected = keep) {
        x <- x[selected]
        truth <- g$projection_truth[selected]
        if (metric == "spearman") {
          x <- abs(x)
          truth <- abs(truth)
        }
        if (length(x) < 2L || sd(x) == 0 || sd(truth) == 0) return(NA_real_)
        cor(x, truth, method = metric)
      }
      thresholded <- ifelse(is.na(g$adjusted_p) | g$adjusted_p > 0.05, 0, g$estimate)
      has_glm <- "nb_glm_estimate" %in% names(g)
      glm_keep <- if (has_glm) keep & is.finite(g$nb_glm_estimate) else rep(FALSE, nrow(g))
      threshold_keep <- is.finite(g$factor_iv_alpha) & is.finite(g$projection_truth) &
        is.finite(thresholded)
      if (has_glm) {
        keep <- glm_keep
        threshold_keep <- threshold_keep & is.finite(g$nb_glm_thresholded)
      }
      scores[[length(scores) + 1L]] <- data.frame(
        family = g$family[1], seed = seed, endogeneity = g$endogeneity[1],
        alignment = g$alignment[1], features = sum(keep),
        factor_iv = rho(g$factor_iv_alpha), association = rho(g$estimate),
        thresholded_features = sum(threshold_keep),
        factor_iv_thresholded = rho(g$factor_iv_alpha, threshold_keep),
        association_thresholded = rho(thresholded, threshold_keep),
        nb_glm = if (has_glm) rho(g$nb_glm_estimate) else NA_real_,
        nb_glm_thresholded = if (has_glm) rho(g$nb_glm_thresholded, threshold_keep) else NA_real_)
    }
  }
}
scores <- do.call(rbind, scores)
stopifnot(nrow(scores) == 80L)
write.csv(scores, file.path(out, paste0("main_", stem, ".csv")), row.names = FALSE)

for (thresholded in c(FALSE, TRUE)) {
  filename <- if (thresholded) paste0("supplement_", stem, "_thresholded.pdf") else paste0("main_", stem, ".pdf")
  pdf(file.path(out, filename), width = 7.5, height = 3.6, useDingbats = FALSE)
  par(mfrow = c(1, 2), mar = c(5.1, 3.7, 2.4, 0.6), mgp = c(2.25, 0.65, 0), las = 1)
  for (family in c("Gaussian", "NB")) {
    a <- scores[scores$family == family, ]
    comparator <- if (family == "Gaussian") "OLS" else "DESeq2"
    values <- list("Factor IV" = if (thresholded) a$factor_iv_thresholded else a$factor_iv)
    values[[comparator]] <- if (thresholded) a$association_thresholded else a$association
    if (family == "NB" && any(is.finite(a$nb_glm))) {
      values[["NB GLM"]] <- if (thresholded) a$nb_glm_thresholded else a$nb_glm
    }
    colors <- c("#0072B2", "#D55E00", "#009E73")[seq_along(values)]
    symbols <- c(16, 17, 15)[seq_along(values)]
    plot(NA, xlim = c(0.55, 4.45), ylim = c(-1, 1), xaxt = "n", xlab = "",
         ylab = axis_label,
         main = if (family == "Gaussian") "A  Gaussian" else "B  Negative binomial")
    abline(h = 0, col = "grey85")
    axis(1, at = 1:4, labels = FALSE)
    mtext(c("Hidden\nAligned", "Hidden\nPartial", "Shared\nAligned", "Shared\nPartial"),
          side = 1, at = 1:4, line = 0.8, cex = 0.72)
    x <- 1 + 2 * (a$endogeneity == "correlated_error") + (a$alignment != "aligned")
    x <- x + seq(-0.06, 0.06, length.out = 10)[match(a$seed, 123:132)]
    positions <- seq(-0.23, 0.23, length.out = length(values))
    for (j in seq_along(values)[-1L]) {
      segments(x + positions[1], values[[1]], x + positions[j], values[[j]], col = "grey80")
    }
    for (j in seq_along(values)) {
      points(x + positions[j], values[[j]], pch = symbols[j], col = colors[j], cex = 0.75)
    }
    legend("bottomleft", names(values), pch = symbols, col = colors, bty = "n", cex = 0.76)
  }
  invisible(dev.off())
}
