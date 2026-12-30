# Run from the repository root: Rscript Simulation/SimulationStudy_Linear_Benchmark.R SEED
source("Simulation/simulate_data.R")
source("Simulation/simulate_analysis.R")

screen_scores <- Sys.getenv("FACTORIV_SCREEN_SCORES", "1") == "1"
args <- commandArgs(TRUE)
if (length(args) != 1L) stop("Supply one integer seed.")
seed <- suppressWarnings(as.integer(args[1L]))
if (is.na(seed) || !grepl("^[0-9]+$", args[1L]) ||
    seed > .Machine$integer.max - 2000L) stop("Supply a valid nonnegative integer seed.")

root <- Sys.getenv("FACTORIV_RESULTS_DIR", "Simulation/output_benchmark")
file <- file.path(root, "Linear", sprintf("seed_%03d.rds", seed))
if (file.exists(file)) stop("Result already exists for seed ", seed)

# Use the notebook outcome as generated. The partially aligned cases add
# the new effect through signal_X, the exposure signal used to generate Y.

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
                             factor_iv_alpha = estimates[["Factor IV"]],
                             projection_truth = alpha_parallel, structural_truth = alpha)
  result <- list(factors = factors, metrics = metrics, associations = associations)
  result
}

save_family <- function(cases, file, fit_rank_cap) {
  result <- lapply(names(cases[[1L]]), function(name) {
    do.call(rbind, lapply(cases, function(case) case[[name]]))
  })
  names(result) <- names(cases[[1L]])
  result$settings <- list(n = 200, p = 100, d = 40, design = "original_notebook",
                         factor_controls = "SimulationStudy.Rmd", fit_rank_cap = fit_rank_cap, shared_error_snr_X = 6,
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

# Part 1. Gaussian / Hidden confounder / Aligned
message("Part 1. Gaussian / Hidden confounder / Aligned")
family <- "Gaussian"
endogeneity <- "confounder"
c <- 3L
snr_X <- 8
tem <- 0.7
diagonal_elements <- 3:5
sim <- simulate_iv_data(n = n, d = d, m = m, c = c, k = k,
                        diagonal_elements = diagonal_elements, tem = tem,
                        snr_X = snr_X, snr_Y = snr_Y, disp = 2,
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
control <- gofar::gofar_control()
control$epsilon <- 1e-7
control$spU <- 1.1
control$spV <- 1.1
control$maxit <- 1000
control$gamma0 <- 1
control$equalphi <- 1
control$lamMaxFac <- 1
control$lamMinFac <- 1e-10
control$se1 <- 1
nlam <- 50
rank.est <- 5L
SD <- 123
set.seed(SD)
fit <- gofar::gofar_s(scale(X, center = FALSE, scale = FALSE),
                      scale(cbind(Q, Z), center = FALSE, scale = FALSE), nrank = rank.est,
                      family = list(gaussian(), binomial(), poisson()),
                      familygroup = rep(1L, ncol(X)), cIndex = seq_len(ncol(Q)),
                      nlambda = nlam, nfold = 5, control = control)
keep <- which(is.finite(fit$D) & fit$D != 0)
B_factor <- matrix(0, ncol(Z), ncol(X))
if (length(keep)) {
  B_factor <- sweep(fit$U[, keep, drop = FALSE], 2L, fit$D[keep], "*") %*%
    t(fit$V[, keep, drop = FALSE])
}
B_ridge <- ridge_gaussian(X, Q, Z, folds)
B <- list("Factor IV" = B_factor, "Ridge IV" = B_ridge)
rank_cap <- rank.est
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
ols <- vapply(seq_len(ncol(X)), function(j) {
  fit <- lm(X[, j] ~ y + Q)
  coef(summary(fit))["y", c("Estimate", "Pr(>|t|)")]
}, numeric(2))
reference <- list(label = "OLS coefficient for y", effect = ols[1L, ],
                  adjusted_p = p.adjust(ols[2L, ], method = "BH"))
case1 <- case_results(seed, family, endogeneity, "aligned",
                      alpha, alpha_parallel, V, kappa, maps, estimates, cosines,
                      true_rank, score_rank, reference, reconstructions)

# Part 2. Gaussian / Hidden confounder / Partially aligned
message("Part 2. Gaussian / Hidden confounder / Partially aligned")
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
ols <- vapply(seq_len(ncol(X)), function(j) {
  fit <- lm(X[, j] ~ y + Q)
  coef(summary(fit))["y", c("Estimate", "Pr(>|t|)")]
}, numeric(2))
reference <- list(label = "OLS coefficient for y", effect = ols[1L, ],
                  adjusted_p = p.adjust(ols[2L, ], method = "BH"))
case2 <- case_results(seed, family, endogeneity, "partially aligned",
                      alpha, alpha_parallel, V, kappa, maps, estimates, cosines,
                      true_rank, score_rank, reference, reconstructions)

# Part 3. Gaussian / Shared error / Aligned
message("Part 3. Gaussian / Shared error / Aligned")
family <- "Gaussian"
endogeneity <- "correlated_error"
affected_pct <- 5
c <- 3L
snr_X <- 6
tem <- 0.5
diagonal_elements <- 3:5
sim <- simulate_iv_data(n = n, d = d, m = m, c = c, k = k,
                        diagonal_elements = diagonal_elements, tem = tem,
                        snr_X = snr_X, snr_Y = snr_Y, disp = 2,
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
control <- gofar::gofar_control()
control$epsilon <- 1e-7
control$spU <- 1.1
control$spV <- 1.1
control$maxit <- 1000
control$gamma0 <- 1
control$equalphi <- 1
control$lamMaxFac <- 1
control$lamMinFac <- 1e-10
control$se1 <- 1
nlam <- 50
rank.est <- 5L
SD <- 123
set.seed(SD)
fit <- gofar::gofar_s(scale(X, center = FALSE, scale = FALSE),
                      scale(cbind(Q, Z), center = FALSE, scale = FALSE), nrank = rank.est,
                      family = list(gaussian(), binomial(), poisson()),
                      familygroup = rep(1L, ncol(X)), cIndex = seq_len(ncol(Q)),
                      nlambda = nlam, nfold = 5, control = control)
keep <- which(is.finite(fit$D) & fit$D != 0)
B_factor <- matrix(0, ncol(Z), ncol(X))
if (length(keep)) {
  B_factor <- sweep(fit$U[, keep, drop = FALSE], 2L, fit$D[keep], "*") %*%
    t(fit$V[, keep, drop = FALSE])
}
B_ridge <- ridge_gaussian(X, Q, Z, folds)
B <- list("Factor IV" = B_factor, "Ridge IV" = B_ridge)
rank_cap <- rank.est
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
ols <- vapply(seq_len(ncol(X)), function(j) {
  fit <- lm(X[, j] ~ y + Q)
  coef(summary(fit))["y", c("Estimate", "Pr(>|t|)")]
}, numeric(2))
reference <- list(label = "OLS coefficient for y", effect = ols[1L, ],
                  adjusted_p = p.adjust(ols[2L, ], method = "BH"))
case3 <- case_results(seed, family, endogeneity, "aligned",
                      alpha, alpha_parallel, V, kappa, maps, estimates, cosines,
                      true_rank, score_rank, reference, reconstructions)

# Part 4. Gaussian / Shared error / Partially aligned
message("Part 4. Gaussian / Shared error / Partially aligned")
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
ols <- vapply(seq_len(ncol(X)), function(j) {
  fit <- lm(X[, j] ~ y + Q)
  coef(summary(fit))["y", c("Estimate", "Pr(>|t|)")]
}, numeric(2))
reference <- list(label = "OLS coefficient for y", effect = ols[1L, ],
                  adjusted_p = p.adjust(ols[2L, ], method = "BH"))
case4 <- case_results(seed, family, endogeneity, "partially aligned",
                      alpha, alpha_parallel, V, kappa, maps, estimates, cosines,
                      true_rank, score_rank, reference, reconstructions)

save_family(list(case1, case2, case3, case4), file, 5L)
