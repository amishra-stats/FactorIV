# Run from the repository root. Optional argument: screening results directory.
args <- commandArgs(TRUE)
root <- if (length(args)) args[1L] else Sys.getenv("FACTORIV_RESULTS_DIR", "Simulation/output_benchmark")
plots <- file.path(root, "plots")
metrics <- do.call(rbind, lapply(c("Linear", "NB"), function(family) {
  read.csv(file.path(root, family, "replicate_metrics.csv"))
}))
rankings <- read.csv(file.path(plots, "main_feature_rankings.csv"))
key <- c("family", "endogeneity", "alignment")
stopifnot(nrow(metrics) == 160L, nrow(rankings) == 80L,
          all(table(metrics[c(key, "method", "seed")]) == 1L),
          all(table(rankings[c(key, "seed")]) == 1L),
          identical(sort(unique(metrics$seed)), 123:132),
          identical(sort(unique(rankings$seed)), 123:132))
rmse <- function(mse) {
  value <- sqrt(mean(mse))
  c(value = value, se = if (value == 0) 0 else sd(mse) / (2 * value * sqrt(length(mse))))
}
average <- function(x) {
  x <- x[is.finite(x)]
  if (!length(x)) return(c(value = NA_real_, se = NA_real_))
  c(value = mean(x), se = sd(x) / sqrt(length(x)))
}
format_cell <- function(x) {
  if (all(is.finite(x))) sprintf("%.2f (%.2f)", x[1], x[2]) else "---"
}
cases <- unique(metrics[key])
cases <- cases[do.call(order, cases), ]
rows <- list()
screen <- list()
for (i in seq_len(nrow(cases))) {
  setting <- cases[i, ]
  in_case <- function(data) Reduce("&", lapply(key, function(k) data[[k]] == setting[[k]]))
  m <- metrics[in_case(metrics), ]
  a <- rankings[in_case(rankings), ]
  f <- m[m$method == "Factor IV", ]
  r <- m[m$method == "Ridge IV", ]
  row <- setting
  for (item in list(
    list(name = "factor_iv_rmse", stat = rmse(f$projection_mse)),
    list(name = "ridge_iv_rmse", stat = rmse(r$projection_mse)),
    list(name = "factor_iv_screened_rmse", stat = rmse(f$screened_projection_mse)),
    list(name = "ridge_iv_screened_rmse", stat = rmse(r$screened_projection_mse)),
    list(name = "ols_or_deseq2_rho", stat = average(a$association)),
    list(name = "nb_glm_rho", stat = average(a$nb_glm))
  )) {
    row[[item$name]] <- item$stat[1]
    row[[paste0(item$name, "_se")]] <- item$stat[2]
  }
  rows[[i]] <- row
  for (method in c("Factor IV", "Ridge IV")) {
    z <- m[m$method == method, ]
    for (variant in c("unscreened", "screened")) {
      prefix <- if (variant == "screened") "screened_" else ""
      projection <- rmse(z[[paste0(prefix, "projection_mse")]])
      factor <- rmse(z[[paste0(prefix, "factor_mse")]])
      rank <- average(z[[paste0(prefix, "rank")]])
      screen[[length(screen) + 1L]] <- data.frame(
        setting, method, variant, projection_rmse = projection[1], projection_se = projection[2],
        factor_rmse = factor[1], factor_se = factor[2], mean_directions = rank[1], directions_se = rank[2])
    }
  }
}
table <- do.call(rbind, rows)
write.csv(table, file.path(plots, "main_methods_comparison.csv"), row.names = FALSE)
write.csv(do.call(rbind, screen), file.path(plots, "screening_summary_with_se.csv"), row.names = FALSE)
latex_rows <- vapply(seq_len(nrow(table)), function(i) {
  row <- table[i, ]
  cell <- function(name) format_cell(unlist(row[c(name, paste0(name, "_se"))]))
  iv_cell <- function(method, suffix) {
    name <- paste0(method, suffix)
    other <- if (method == "factor_iv") "ridge_iv" else "factor_iv"
    if (row[[name]] < row[[paste0(other, suffix)]]) {
      return(sprintf("\\textbf{%.2f} (%.2f)", row[[name]], row[[paste0(name, "_se")]]))
    }
    cell(name)
  }
  stack <- function(method) paste0("\\shortstack[r]{", iv_cell(method, "_rmse"),
                                  " \\\\ ", iv_cell(method, "_screened_rmse"), "}")
  cells <- c(stack("factor_iv"), stack("ridge_iv"), cell("ols_or_deseq2_rho"), cell("nb_glm_rho"))
  paste(paste(c(if (row$family == "Gaussian") "G" else "NB",
                if (row$endogeneity == "confounder") "HC" else "SE",
                if (row$alignment == "aligned") "A" else "P", cells),
              collapse = " & "), "\\\\")
}, "")
writeLines(c("\\begingroup\\footnotesize\\setlength{\\tabcolsep}{2pt}",
             "\\begin{tabular}{@{}lllrr|rr@{}}", "\\hline",
             " & & & \\multicolumn{2}{c|}{IV RMSE} & \\multicolumn{2}{c}{Association $\\rho$} \\\\",
             "Exp. & End. & Aln. & Factor IV & Ridge IV & OLS/DE & GLM \\\\", "\\hline",
             latex_rows, "\\hline", "\\end{tabular}\\endgroup"),
           file.path(plots, "main_methods_comparison.tex"))
