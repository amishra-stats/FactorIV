# Run from the repository root: Rscript Simulation/SimulationStudy_NB_Benchmark.R SEED
source("Simulation/simulate_data.R")
source("Simulation/simulate_analysis.R")

screen_scores <- Sys.getenv("FACTORIV_SCREEN_SCORES", "1") == "1"
args <- commandArgs(TRUE)
if (length(args) != 1L) stop("Supply one integer seed.")
seed <- suppressWarnings(as.integer(args[1L]))
if (is.na(seed) || !grepl("^[0-9]+$", args[1L]) ||
    seed > .Machine$integer.max - 2000L) stop("Supply a valid nonnegative integer seed.")

root <- Sys.getenv("FACTORIV_RESULTS_DIR", "Simulation/output_benchmark")
file <- file.path(root, "NB", sprintf("seed_%03d.rds", seed))
if (file.exists(file)) {
  message("Using existing NB result: ", file)
  quit(save = "no")
}
stopifnot(requireNamespace("DESeq2", quietly = TRUE))

# Use the notebook outcome as generated. The partially aligned cases add
# the new effect through signal_X, the exposure signal used to generate Y.

fit_nb_association <- function(X, Q, y) {
  results <- vapply(seq_len(ncol(X)), function(j) {
    counts <- X[, j]
    if (!any(counts > 0)) return(c(NA_real_, NA_real_))
    fit <- tryCatch(MASS::glm.nb(counts ~ Q + y), error = function(e) NULL)
    if (is.null(fit) || !isTRUE(fit$converged)) return(c(NA_real_, NA_real_))
    coefficients <- coef(summary(fit))
    if (!("y" %in% rownames(coefficients))) return(c(NA_real_, NA_real_))
    unname(coefficients["y", c("Estimate", "Pr(>|z|)")])
  }, numeric(2))
  p_value <- results[2L, ]
  adjusted_p <- p.adjust(p_value, method = "BH", n = ncol(X))
  estimate <- results[1L, ]
  list(estimate = estimate, p_value = p_value, adjusted_p = adjusted_p,
       thresholded = ifelse(is.na(adjusted_p) | adjusted_p > 0.05, 0, estimate))
}

# Format the estimates already computed in each case for the existing summaries.
case_results <- function(seed, family, endogeneity, alignment, alpha, alpha_parallel,
                         V, kappa, maps, estimates, cosines, true_rank, score_rank,
                         reference, reconstructions) {
  r <- ncol(V)
  factors <- do.call(rbind, lapply(names(estimates), function(method) {
    data.frame(seed, family, endogeneity, alignment, method, factor = seq_len(r), truth = kappa,
               estimate = drop(crossprod(V, estimates[[method]])),
               loading_cosine = cosines[[method]])
  }))
  metrics <- do.call(rbind, lapply(names(estimates), function(method) {
    a <- estimates[[method]]
    data.frame(seed, family, endogeneity, alignment, method, rank = ncol(maps[[method]]$V),
               true_rank = true_rank, instrument_score_rank = score_rank,
               factor_mse = mean((drop(crossprod(V, a)) - kappa)^2),
               projection_mse = mean((a - alpha_parallel)^2),
               full_mse = mean((a - alpha)^2), gap_squared = sum((alpha - alpha_parallel)^2))
  }))
  if (screen_scores) {
    for (i in seq_len(nrow(metrics))) {
      screened <- reconstructions[[metrics$method[i]]]
      metrics$screened_rank[i] <- screened$retained
      metrics$screened_projection_mse[i] <- mean((screened$screened - alpha_parallel)^2)
      metrics$screened_factor_mse[i] <- mean((drop(crossprod(V, screened$screened)) - kappa)^2)
    }
  }
  associations <- data.frame(seed, family, endogeneity, alignment, feature = seq_len(nrow(V)),
                             reference = reference$label, estimate = reference$effect,
                             adjusted_p = reference$adjusted_p,
                             alpha_naive = reference$alpha_naive,
                             nb_glm_estimate = reference$nb_glm$estimate,
                             nb_glm_p_value = reference$nb_glm$p_value,
                             nb_glm_adjusted_p = reference$nb_glm$adjusted_p,
                             nb_glm_thresholded = reference$nb_glm$thresholded,
                             factor_iv_alpha = estimates[["Factor IV"]],
                             projection_truth = alpha_parallel, structural_truth = alpha)
  # Reproduce the notebook's descriptive comparison against the full alpha.
  alpha_iv <- estimates[["Factor IV"]]
  alpha_naive <- reference$alpha_naive
  mse_iv <- mean((alpha_iv - alpha)^2)
  mse_naive <- mean((alpha_naive - alpha)^2)
  squared_correlation <- function(estimate) {
    if (sd(estimate) == 0 || sd(alpha) == 0) return(NA_real_)
    cor(alpha, estimate)^2
  }
  r2_iv <- squared_correlation(alpha_iv)
  r2_naive <- squared_correlation(alpha_naive)
  notebook_comparison <- data.frame(seed, family, endogeneity, alignment,
                                    mse_iv, mse_naive, r2_iv, r2_naive)
  cat("---- Performance Summary ----\n")
  cat(sprintf("IV model:     MSE = %.4f | R-squared = %.3f\n", mse_iv, r2_iv))
  cat(sprintf("Naive model:  MSE = %.4f | R-squared = %.3f\n", mse_naive, r2_naive))
  result <- list(factors = factors, metrics = metrics, associations = associations,
                 notebook_comparison = notebook_comparison)
  result
}

save_family <- function(cases, file, fit_rank_cap) {
  result <- lapply(names(cases[[1L]]), function(name) {
    do.call(rbind, lapply(cases, function(case) case[[name]]))
  })
  names(result) <- names(cases[[1L]])
  result$settings <- list(n = 200, p = 100, d = 40, design = "original_notebook",
                         factor_controls = "SimulationStudy.Rmd", fit_rank_cap = fit_rank_cap, shared_error_snr_X = 5,
                         shared_error_affected_pct = affected_pct, ridge_folds = 5L, screen_scores = screen_scores)
  dir.create(dirname(file), recursive = TRUE, showWarnings = FALSE)
  temporary <- tempfile(tmpdir = dirname(file))
  saveRDS(result, temporary)
  if (!file.rename(temporary, file)) stop("Could not save ", file)
  message("Saved ", file)
}

n <- 200
d <- 100
m <- 40
k <- 3L
snr_Y <- 5

# Part 1. NB / Hidden confounder / Aligned
message("Part 1. NB / Hidden confounder / Aligned")
family <- "NB"
endogeneity <- "confounder"
c <- 2L
snr_X <- 8
tem <- 0.7
diagonal_elements <- 1:3
sim <- simulate_iv_data(n = n, d = d, m = m, c = c, k = k,
                        diagonal_elements = diagonal_elements, tem = tem,
                        snr_X = snr_X, snr_Y = snr_Y, disp = 5,
                        family = family, endog_mode = endogeneity, seed = seed)
X <- sim$X
Q <- sim$Q
Z <- sim$Z
V <- t(sim$betaV)
alpha_parallel <- drop(sim$alpha)
kappa <- drop(crossprod(V, alpha_parallel))
true_rank <- qr(sim$beta)$rank
score_rank <- qr(qr.resid(qr(cbind(1, Q)), Z %*% sim$beta))$rank
stopifnot(true_rank == k, score_rank == k)

set.seed(seed + 2000L)
folds <- sample(rep(1:5, length.out = n))
# Fitting controls from SimulationStudy.Rmd.
set.seed(1234)
offset <- log(10) * matrix(1, nrow(X), ncol(X))
cIndex <- if (ncol(Q) == 0L) NULL else seq_len(ncol(Q))
control_nbfar <- nbfar::nbfar_control(
  initmaxit = 500, gamma0 = 1, spU = 0.9, spV = 0.9,
  lamMinFac = 1e-10, epsilon = 1e-4, lamMaxFac = 1,
  initepsilon = 1e-9, use_1se = FALSE, cv_use_normalized = FALSE
)
nlam <- 20
SD <- 123
set.seed(SD)
maxrank <- 8L
nthread <- 5L
fit <- nbfar::nbfar(X, cbind(Q, Z), maxrank = maxrank, cIndex = cIndex,
                   ofset = offset, nfold = 5, nthread = nthread,
                   nlambda = nlam, control = control_nbfar)
keep <- which(is.finite(fit$D) & fit$D != 0)
B_factor <- matrix(0, ncol(Z), ncol(X))
if (length(keep)) {
  B_factor <- sweep(fit$U[, keep, drop = FALSE], 2L, fit$D[keep], "*") %*%
    t(fit$V[, keep, drop = FALSE])
}
B_ridge <- ridge_nb(X, Q, Z, offset, folds)
B <- list("Factor IV" = B_factor, "Ridge IV" = B_ridge)
rank_cap <- maxrank
V_factor <- fit$V[, keep, drop = FALSE]
ZU <- matrix(0, nrow(Z), length(keep))
if (length(keep)) ZU <- Z %*% sweep(fit$U[, keep, drop = FALSE], 2L, fit$D[keep], "*")
maps <- list("Factor IV" = list(V = V_factor, scores = ZU),
             "Ridge IV" = iv_exposure_map(B_ridge, Z, rank_cap))
cosines <- lapply(B, function(b) loading_match(V, b, Z, rank_cap))

alpha <- alpha_parallel

y <- drop(sim$Y)
# Match the notebook's second-stage regression and loading back-map.
reconstructions <- lapply(maps, iv_screening_fit, y = y, Q = Q, screen = screen_scores)
estimates <- lapply(reconstructions, function(x) x$unscreened)
alpha_naiv_deseq <- estimate_alpha_naive_deseq2(X = X, Q = Q, y = y, alpha_level = 0.05)
deseq <- alpha_naiv_deseq$res_df
reference <- list(label = "DESeq2 log2 fold change for y",
                  effect = deseq$log2FoldChange, adjusted_p = deseq$padj,
                  alpha_naive = alpha_naiv_deseq$alpha_naive,
                  nb_glm = fit_nb_association(X, Q, y))
case1 <- case_results(seed, family, endogeneity, "aligned",
                      alpha, alpha_parallel, V, kappa, maps, estimates, cosines,
                      true_rank, score_rank, reference, reconstructions)

# Part 2. NB / Hidden confounder / Partially aligned
message("Part 2. NB / Hidden confounder / Partially aligned")
# Reuse the data, disturbance, and fitted first stages from the preceding case.
# The new effect has norm 0.8 and leaves the instrument-induced effect fixed.
untouched <- which(colSums(abs(sim$betaV)) == 0)
alpha_perp <- numeric(ncol(X))
if (length(untouched) >= 2L) {
  alpha_perp[untouched[1:2]] <- c(1, -1) * 0.8 / sqrt(2)
} else {
  alpha_perp <- 0.8 * qr.Q(qr(V), complete = TRUE)[, k + 1L]
}
stopifnot(max(abs(sim$beta %*% alpha_perp)) < 1e-10)
alpha <- alpha_parallel + alpha_perp

y <- drop(sim$Y) + drop(sim$signal_X %*% alpha_perp)
# Match the notebook's second-stage regression and loading back-map.
reconstructions <- lapply(maps, iv_screening_fit, y = y, Q = Q, screen = screen_scores)
estimates <- lapply(reconstructions, function(x) x$unscreened)
alpha_naiv_deseq <- estimate_alpha_naive_deseq2(X = X, Q = Q, y = y, alpha_level = 0.05)
deseq <- alpha_naiv_deseq$res_df
reference <- list(label = "DESeq2 log2 fold change for y",
                  effect = deseq$log2FoldChange, adjusted_p = deseq$padj,
                  alpha_naive = alpha_naiv_deseq$alpha_naive,
                  nb_glm = fit_nb_association(X, Q, y))
case2 <- case_results(seed, family, endogeneity, "partially aligned",
                      alpha, alpha_parallel, V, kappa, maps, estimates, cosines,
                      true_rank, score_rank, reference, reconstructions)

# Part 3. NB / Shared error / Aligned
message("Part 3. NB / Shared error / Aligned")
family <- "NB"
endogeneity <- "correlated_error"
affected_pct <- 5
c <- 2L
snr_X <- 5
tem <- 0.5
diagonal_elements <- 1:3
sim <- simulate_iv_data(n = n, d = d, m = m, c = c, k = k,
                        diagonal_elements = diagonal_elements, tem = tem,
                        snr_X = snr_X, snr_Y = snr_Y, disp = 5,
                        family = family, endog_mode = endogeneity, seed = seed,
                        affected_pct = affected_pct)
X <- sim$X
Q <- sim$Q
Z <- sim$Z
V <- t(sim$betaV)
alpha_parallel <- drop(sim$alpha)
kappa <- drop(crossprod(V, alpha_parallel))
true_rank <- qr(sim$beta)$rank
score_rank <- qr(qr.resid(qr(cbind(1, Q)), Z %*% sim$beta))$rank
stopifnot(true_rank == k, score_rank == k)

set.seed(seed + 2000L)
folds <- sample(rep(1:5, length.out = n))
# Fitting controls from SimulationStudy.Rmd.
set.seed(1234)
offset <- log(10) * matrix(1, nrow(X), ncol(X))
cIndex <- if (ncol(Q) == 0L) NULL else seq_len(ncol(Q))
control_nbfar <- nbfar::nbfar_control(
  initmaxit = 500, gamma0 = 1, spU = 0.9, spV = 0.9,
  lamMinFac = 1e-10, epsilon = 1e-4, lamMaxFac = 1,
  initepsilon = 1e-9, use_1se = FALSE, cv_use_normalized = FALSE
)
nlam <- 20
SD <- 123
set.seed(SD)
maxrank <- 8L
nthread <- 5L
fit <- nbfar::nbfar(X, cbind(Q, Z), maxrank = maxrank, cIndex = cIndex,
                   ofset = offset, nfold = 5, nthread = nthread,
                   nlambda = nlam, control = control_nbfar)
keep <- which(is.finite(fit$D) & fit$D != 0)
B_factor <- matrix(0, ncol(Z), ncol(X))
if (length(keep)) {
  B_factor <- sweep(fit$U[, keep, drop = FALSE], 2L, fit$D[keep], "*") %*%
    t(fit$V[, keep, drop = FALSE])
}
B_ridge <- ridge_nb(X, Q, Z, offset, folds)
B <- list("Factor IV" = B_factor, "Ridge IV" = B_ridge)
rank_cap <- maxrank
V_factor <- fit$V[, keep, drop = FALSE]
ZU <- matrix(0, nrow(Z), length(keep))
if (length(keep)) ZU <- Z %*% sweep(fit$U[, keep, drop = FALSE], 2L, fit$D[keep], "*")
maps <- list("Factor IV" = list(V = V_factor, scores = ZU),
             "Ridge IV" = iv_exposure_map(B_ridge, Z, rank_cap))
cosines <- lapply(B, function(b) loading_match(V, b, Z, rank_cap))

alpha <- alpha_parallel

y <- drop(sim$Y)
# Match the notebook's second-stage regression and loading back-map.
reconstructions <- lapply(maps, iv_screening_fit, y = y, Q = Q, screen = screen_scores)
estimates <- lapply(reconstructions, function(x) x$unscreened)
alpha_naiv_deseq <- estimate_alpha_naive_deseq2(X = X, Q = Q, y = y, alpha_level = 0.05)
deseq <- alpha_naiv_deseq$res_df
reference <- list(label = "DESeq2 log2 fold change for y",
                  effect = deseq$log2FoldChange, adjusted_p = deseq$padj,
                  alpha_naive = alpha_naiv_deseq$alpha_naive,
                  nb_glm = fit_nb_association(X, Q, y))
case3 <- case_results(seed, family, endogeneity, "aligned",
                      alpha, alpha_parallel, V, kappa, maps, estimates, cosines,
                      true_rank, score_rank, reference, reconstructions)

# Part 4. NB / Shared error / Partially aligned
message("Part 4. NB / Shared error / Partially aligned")
# Reuse the data, disturbance, and fitted first stages from the preceding case.
# The new effect has norm 0.8 and leaves the instrument-induced effect fixed.
untouched <- which(colSums(abs(sim$betaV)) == 0)
alpha_perp <- numeric(ncol(X))
if (length(untouched) >= 2L) {
  alpha_perp[untouched[1:2]] <- c(1, -1) * 0.8 / sqrt(2)
} else {
  alpha_perp <- 0.8 * qr.Q(qr(V), complete = TRUE)[, k + 1L]
}
stopifnot(max(abs(sim$beta %*% alpha_perp)) < 1e-10)
alpha <- alpha_parallel + alpha_perp

y <- drop(sim$Y) + drop(sim$signal_X %*% alpha_perp)
# Match the notebook's second-stage regression and loading back-map.
reconstructions <- lapply(maps, iv_screening_fit, y = y, Q = Q, screen = screen_scores)
estimates <- lapply(reconstructions, function(x) x$unscreened)
alpha_naiv_deseq <- estimate_alpha_naive_deseq2(X = X, Q = Q, y = y, alpha_level = 0.05)
deseq <- alpha_naiv_deseq$res_df
reference <- list(label = "DESeq2 log2 fold change for y",
                  effect = deseq$log2FoldChange, adjusted_p = deseq$padj,
                  alpha_naive = alpha_naiv_deseq$alpha_naive,
                  nb_glm = fit_nb_association(X, Q, y))
case4 <- case_results(seed, family, endogeneity, "partially aligned",
                      alpha, alpha_parallel, V, kappa, maps, estimates, cosines,
                      true_rank, score_rank, reference, reconstructions)

save_family(list(case1, case2, case3, case4), file, 8L)
