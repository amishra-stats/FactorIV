# Run from the repository root:
# Rscript Simulation/output_analysis.R [results-folder] [plots-folder] [--tables-only | --main-only]
# The full run refits only the selected seed/mechanism pairs for diagnostic plots.
args <- commandArgs(TRUE)
tables_only <- "--tables-only" %in% args
main_only <- "--main-only" %in% args
args <- args[!args %in% c("--tables-only", "--main-only")]
results <- if (length(args)) args[1L] else Sys.getenv("FACTORIV_RESULTS_DIR", "Simulation/output_benchmark")
plots <- if (length(args) >= 2L) args[2L] else file.path(results, "plots")
dir.create(plots, recursive = TRUE, showWarnings = FALSE)
folders <- file.path(results, c("Linear", "NB"))
read_result <- function(name) {
  tables <- lapply(folders, function(folder) {
    path <- file.path(folder, paste0(name, ".csv"))
    if (!file.exists(path)) stop("Missing benchmark output: ", path)
    read.csv(path)
  })
  columns <- unique(unlist(lapply(tables, names)))
  do.call(rbind, lapply(tables, function(table) {
    for (column in setdiff(columns, names(table))) table[[column]] <- NA
    table[columns]
  }))
}
write_result <- function(x, name) write.csv(x, file.path(plots, paste0(name, ".csv")), row.names = FALSE)
summary <- read_result("method_summary")
metrics <- read_result("replicate_metrics")
factors <- read_result("factor_estimates")
associations <- read_result("association_reference")
keys <- c("family", "endogeneity", "alignment")
methods <- c("Factor IV", "Ridge IV")
colors <- setNames(c("#0072B2", "#D55E00"), methods)
stopifnot(nrow(unique(metrics[keys])) == 8L)
counts <- table(interaction(metrics[keys], drop = TRUE), metrics$method)
stopifnot(setequal(colnames(counts), methods), all(counts > 0L), length(unique(as.vector(counts))) == 1L)

# Delta-method Monte Carlo SE based on the replicate-level MSEs.
pooled_rmse <- function(mse) {
  rmse <- sqrt(mean(mse))
  se <- if (length(mse) < 2L) NA_real_ else if (rmse == 0) 0 else
    sd(mse) / (2 * rmse * sqrt(length(mse)))
  c(rmse = rmse, se = se)
}
stopifnot(all(is.finite(metrics$projection_mse)),
          !anyDuplicated(metrics[c(keys, "seed", "method")]))
pooled <- aggregate(projection_mse ~ family + endogeneity + alignment + method,
                    data = metrics, FUN = pooled_rmse)
as_column <- function(method, prefix) {
  selected <- pooled$method == method
  out <- pooled[selected, keys]
  out[[paste0(prefix, "_RMSE")]] <- pooled$projection_mse[selected, "rmse"]
  out[[paste0(prefix, "_SE")]] <- pooled$projection_mse[selected, "se"]
  out
}
main <- merge(as_column("Factor IV", "factor_IV"), as_column("Ridge IV", "ridge_IV"), by = keys)
# DESeq2 estimates log2 fold changes per unit outcome. The simulation supplies
# no truth on that association scale for the projected causal RMSE.
main$DESeq2_RMSE <- NA_real_
main$DESeq2_SE <- NA_real_
stopifnot(nrow(main) == 8L)
write_result(main, "main_simulation_table")
format_rmse <- function(rmse, se) sprintf("%.3f (%.3f)", rmse, se)
latex_rows <- paste(main$family,
                    ifelse(main$endogeneity == "confounder", "Hidden", "Shared error"),
                    ifelse(main$alignment == "aligned", "Aligned", "Partial"),
                    format_rmse(main$factor_IV_RMSE, main$factor_IV_SE),
                    format_rmse(main$ridge_IV_RMSE, main$ridge_IV_SE),
                    ifelse(main$family == "NB", "N/E", "---"), sep = " & ")
writeLines(c("% Feature-space projection RMSE with Monte Carlo SE in parentheses.",
             "% N/E indicates a different estimand. DESeq2 estimates log2 fold change per unit outcome.",
             "% Dashes indicate that DESeq2 is inapplicable for Gaussian exposures.",
             "\\begingroup\\footnotesize\\setlength{\\tabcolsep}{3pt}",
             "\\begin{tabular}{@{}lllrrc@{}}", "\\hline",
             "Exposure & Endog. & Alignment & Factor IV & Ridge IV & DESeq2 \\\\", "\\hline",
             paste0(latex_rows, " \\\\"), "\\hline", "\\end{tabular}\\endgroup"),
           file.path(plots, "main_simulation_table.tex"))
if (main_only) quit(save = "no")

write_result(summary, "supplement_iv_diagnostics")
write_result(read_result("factor_summary"), "supplement_factor_recovery")
write_result(read_result("paired_iv_comparison"), "supplement_paired_iv")
write_result(associations, "supplement_association_estimates")
design <- data.frame(
  family = rep(c("Gaussian", "NB"), each = 2L), endogeneity = rep(c("confounder", "correlated_error"), 2L),
  n = 200, exposures = 100, instruments = 40, controls = rep(c(3, 2), each = 2L),
  generating_rank = 3, diagonal_weights = rep(c("3, 4, 5", "1, 2, 3"), each = 2L),
  snr_X = c(8, 5), snr_Y = 5, tem = c(0.7, 0.5),
  gap_aligned_squared = 0, gap_partially_aligned_squared = 0.64)
settings <- lapply(folders, function(folder) {
  saved <- list.files(folder, pattern = "^seed_[0-9]+[.]rds$", full.names = TRUE)
  if (!length(saved)) stop("Missing seed results in ", folder)
  readRDS(saved[1L])$settings
})
rank_caps <- vapply(settings, function(s) if (is.null(s$fit_rank_cap)) 3L else s$fit_rank_cap, integer(1))
ridge_folds <- vapply(settings, function(s) if (is.null(s$ridge_folds)) 3L else s$ridge_folds, integer(1))
for (i in seq_along(settings)) {
  if (!is.null(settings[[i]]$shared_error_snr_X)) {
    design$snr_X[2L * i] <- settings[[i]]$shared_error_snr_X
  }
}
write_result(design, "supplement_simulation_design")
controls <- data.frame(
  family = c("Gaussian", "NB"), fit = c("GOFAR", "NB-FAR"),
  penalty_count = c(50, 20), folds = 5, fitting_seed = 123, fitted_rank_cap = rank_caps,
  epsilon = c(1e-7, 1e-4), spU = c(1.1, 0.9), spV = c(1.1, 0.9),
  maxit = c(1000, 5000), initmaxit = c(2000, 500),
  gamma0 = 1, lamMaxFac = 1, lamMinFac = 1e-10,
  selection = c("one standard error", "best CV score"),
  ridge = c("Gaussian ridge", "NB log-link ridge; grid 3, 1, 0.3, 0.1, 0.03, 0.01"),
  ridge_folds = ridge_folds
)
write_result(controls, "supplement_fitting_controls")

writeLines(c("Gaussian GOFAR: 50 penalties, 5 folds, epsilon=1e-7, spU=spV=1.1, maxit=1000,",
             "gamma0=equalphi=lamMaxFac=se1=1, lamMinFac=1e-10, fitting seed=123.",
             "NB-FAR: 20 penalties, 5 folds, initmaxit=500, gamma0=1, spU=spV=0.9,",
             "lamMinFac=1e-10, epsilon=1e-4, lamMaxFac=1, initepsilon=1e-9,",
             "use_1se=FALSE, cv_use_normalized=FALSE, fitting seed=123, dispersion=5 in the generator.",
             sprintf("Ridge: %d Gaussian and %d NB folds, unpenalized controls, rank caps of %d and %d.",
                     ridge_folds[1L], ridge_folds[2L], rank_caps[1L], rank_caps[2L]),
             "NB hidden-confounder snr_X calibrates an error term omitted from its count log mean."),
           file.path(plots, "supplement_fitting_controls.txt"))

# One illustrative seed per case. Use both methods' mean projection MSE so
# the rule does not choose a different replicate for each method.
picked <- aggregate(projection_mse ~ family + endogeneity + alignment + seed, metrics, mean)
picked <- picked[order(picked$projection_mse, picked$seed), ]
picked <- picked[!duplicated(picked[keys]), ]
picked <- picked[order(picked$family, picked$endogeneity, picked$alignment), ]
names(picked)[5L] <- "mean_IV_projection_MSE"
write_result(picked, "illustrative_seed_selection")

same_case <- function(data, row) {
  data[data$family == row$family & data$endogeneity == row$endogeneity &
         data$alignment == row$alignment & data$seed == row$seed, ]
}
case_title <- function(row) {
  paste(row$family, gsub("_", " ", row$endogeneity), row$alignment,
        paste("seed", row$seed), sep = " | ")
}
scatter <- function(truth, estimates, xlab, ylab, main) {
  bounds <- range(c(truth, unlist(estimates)), finite = TRUE)
  plot(truth, truth, type = "n", xlim = bounds, ylim = bounds, xlab = xlab,
       ylab = ylab, main = main)
  abline(0, 1, col = "grey60", lty = 2)
  for (method in names(estimates)) {
    points(truth, estimates[[method]], pch = 16, cex = 0.5,
           col = adjustcolor(colors[method], alpha.f = 0.55))
  }
}

pdf(file.path(plots, "supplement_factor_recovery.pdf"), width = 10, height = 4.8)
par(mfrow = c(1, 2), mar = c(4.3, 4.3, 3, 1))
for (family in c("Gaussian", "NB")) {
  f <- factors[factors$family == family, ]
  plot(f$truth, f$estimate, type = "n", xlim = range(f$truth, finite = TRUE),
       ylim = range(c(f$truth, f$estimate), finite = TRUE),
       xlab = "Generating factor effect", ylab = "Estimated factor effect", main = family)
  abline(0, 1, col = "grey60", lty = 2)
  points(f$truth, f$estimate, pch = c(16, 17, 15)[f$factor],
         col = adjustcolor(colors[f$method], alpha.f = 0.65))
  legend("topleft", methods, col = colors, pch = 16, bty = "n", cex = 0.8)
  legend("bottomright", paste("Factor", 1:3), pch = c(16, 17, 15), bty = "n", cex = 0.8)
}
invisible(dev.off())

association_panel <- function(row) {
  a <- same_case(associations, row)
  if (any(is.finite(a$estimate))) {
    plot(a$projection_truth, a$estimate, pch = 16, cex = 0.55, main = "Association reference",
         xlab = "True instrument-aligned feature effect", ylab = a$reference[1L])
    abline(h = 0, lty = 2, col = "grey60")
  } else {
    plot.new()
    text(0.5, 0.5, "Association reference unavailable")
  }
}
pdf(file.path(plots, "supplement_association_reference.pdf"), width = 10, height = 8)
par(mfrow = c(2, 2), mar = c(4.5, 4.7, 3.5, 0.8))
for (i in seq_len(nrow(picked))) {
  association_panel(picked[i, ])
  mtext(case_title(picked[i, ]), side = 3, line = 0.3, cex = 0.68)
}
invisible(dev.off())

# These two figures come from the separate sample-size experiments.
gap_figures <- c(supplement_identification_gap = "factoriv_gap_simulation.pdf",
                 supplement_nonaligned_effect = "factoriv_nonaligned_effect.pdf")
for (name in names(gap_figures)) {
  original <- file.path("Documentation", "figures", gap_figures[[name]])
  if (file.exists(original)) {
    stopifnot(file.copy(original, file.path(plots, paste0(name, ".pdf")), overwrite = TRUE))
  }
}

if (!tables_only && is.null(settings[[1L]]$ridge_folds)) {
  Sys.setenv(OPENBLAS_NUM_THREADS = "1", OMP_NUM_THREADS = "1", VECLIB_MAXIMUM_THREADS = "1")
  cache <- file.path(results, "illustrative_refits")
  dir.create(cache, showWarnings = FALSE)
  refits <- unique(picked[c("family", "endogeneity", "seed")])
  refit_key <- function(row) paste(row$family, row$endogeneity, row$seed, sep = "_")
  refit <- function(i) {
    row <- refits[i, ]
    key <- refit_key(row)
    saved <- file.path(cache, paste0(key, ".rds"))
    if (file.exists(saved)) return(saved)
    env <- new.env()
    stem <- if (row$family == "Gaussian") "Linear" else "NB"
    sys.source(file.path("Simulation", paste0("SimulationStudy_", stem, ".R")), envir = env)
    run <- readRDS(file.path(results, stem, sprintf("seed_%03d.rds", row$seed)))
    # Use the saved association estimates for plots. Only the IV maps need refitting.
    no_association <- function(X, Q, y) {
      list(label = "Saved separately", effect = rep(NA_real_, ncol(X)),
           adjusted_p = rep(NA_real_, ncol(X)))
    }
    fit_cases <- get("fit_alignment_cases", envir = env, inherits = TRUE)
    cases <- fit_cases(row$seed, run$settings, row$family, row$endogeneity,
                                     env$fit_factor, env$fit_ridge, no_association,
                                     collect_plots = TRUE)
    for (case in cases) {
      previous <- same_case(metrics, case$metrics[1L, ])
      previous <- previous[match(case$metrics$method, previous$method), ]
      stopifnot(isTRUE(all.equal(case$metrics$projection_mse, previous$projection_mse,
                                tolerance = 1e-7)))
    }
    temporary <- tempfile(tmpdir = cache)
    saveRDS(cases, temporary)
    if (!file.rename(temporary, saved)) stop("Could not save ", saved)
    message("Finished diagnostic refit: ", key)
    saved
  }
  workers <- as.integer(Sys.getenv("PLOT_WORKERS", "4"))
  stopifnot(is.finite(workers), workers >= 1L)
  paths <- if (workers > 1L && .Platform$OS.type == "unix") {
    parallel::mclapply(seq_len(nrow(refits)), refit, mc.cores = workers)
  } else lapply(seq_len(nrow(refits)), refit)
  failed <- vapply(paths, inherits, logical(1), "try-error")
  if (any(failed)) stop("Diagnostic refits failed: ", paste(unlist(paths[failed]), collapse = "\n"))
  stopifnot(all(file.exists(unlist(paths))))
  diagnostics <- setNames(lapply(paths, readRDS),
                          vapply(seq_len(nrow(refits)), function(i) refit_key(refits[i, ]), ""))

  pdf(file.path(plots, "illustrative_notebook_plots.pdf"), width = 12, height = 8)
  for (i in seq_len(nrow(picked))) {
    row <- picked[i, ]
    d <- diagnostics[[refit_key(row)]][[row$alignment]]$plots
    par(mfrow = c(2, 3), mar = c(4.3, 4.5, 2.8, 0.7), oma = c(0, 0, 2.5, 0))
    scatter(d$y, d$estimated_y, "Observed outcome", "Fitted outcome", "In-sample outcome fit")
    scatter(c(d$B), lapply(d$estimated_B, c), "Generating coefficient", "Estimated coefficient",
            "First-stage map")
    scatter(d$signal, d$estimated_signal, "Generating signal", "Estimated signal",
            "Instrument-driven outcome signal")
    scatter(d$projection, d$estimated_projection, "Generating projection", "Estimated projection",
            "Feature-space effect")
    association_panel(row)
    paths <- Filter(function(x) length(x) && any(is.finite(x)), d$cv_paths)
    if (length(paths)) {
      plot(NA, xlim = c(1, max(lengths(paths))), ylim = range(unlist(paths), finite = TRUE),
           xlab = "Penalty index", ylab = "Mean CV criterion", main = "Factor IV tuning")
      for (k in seq_along(paths)) lines(paths[[k]], col = k)
    } else {
      plot.new()
      text(0.5, 0.5, "No finite CV path")
    }
    mtext(paste0(case_title(row), " | Blue: Factor IV | Orange: Ridge IV | Selected illustration"),
          outer = TRUE, font = 2, cex = 0.85)
  }
  invisible(dev.off())
}
message("Wrote simulation tables and figures to ", plots)
