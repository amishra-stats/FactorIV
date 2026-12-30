# Reconstruct the two Gaussian sample-size experiments described in the supplement.
args <- commandArgs(trailingOnly = TRUE)
out <- if (length(args)) args[1] else "Simulation/output_identification_gap"
reps <- if (length(args) >= 2L) as.integer(args[2]) else 150L
stopifnot(length(args) <= 2L, is.finite(reps), reps >= 1L)
dir.create(out, recursive = TRUE, showWarnings = FALSE)
set.seed(123)

basis <- function(size, rank) {
  loadings <- matrix(0, size, rank)
  for (k in seq_len(rank)) loadings[2 * k + c(-1L, 0L), k] <- c(1, -1) / sqrt(2)
  loadings
}

run_design <- function(design, sizes, d, p, singular_values, kappa, gaps) {
  rank <- length(kappa)
  U <- basis(d, rank)
  V <- basis(p, rank)
  B <- U %*% diag(singular_values) %*% t(V)
  alpha_parallel <- drop(V %*% kappa)
  direction <- numeric(p)
  if (design == "fixed") {
    direction[c(1, 2, 13, 14)] <- c(0.5, 0.5, -0.5, 0.5)
  } else {
    direction[p] <- 1
  }
  stopifnot(max(abs(crossprod(V, direction))) < 1e-12)
  control <- gofar::gofar_control()
  control$maxit <- 1000L
  control$initmaxit <- 500L
  results <- vector("list", length(sizes) * reps)
  index <- 0L
  for (n in sizes) {
    message(design, " design, n = ", n)
    for (replicate in seq_len(reps)) {
      Z <- matrix(rnorm(n * d), n, d)
      q <- rnorm(n)
      h <- rnorm(n)
      errors <- matrix(rnorm(n * p), n, p)
      errors <- errors + outer(h, 0.5 * V[, 1] + 0.5 * max(gaps) * direction)
      X <- Z %*% B + outer(q, V[, 1]) + errors
      alpha <- alpha_parallel
      if (design == "fixed") alpha <- alpha + gaps * direction
      y <- drop(X %*% alpha) + q + 0.6 * h + rnorm(n)
      Q <- cbind(1, q)
      fit <- gofar::gofar_p(X, cbind(Q, Z), nrank = rank, nlambda = 10L,
                            family = list(gaussian(), binomial(), poisson()),
                            familygroup = rep(1L, p), cIndex = 1:2,
                            nfold = 3L, control = control, verbose = FALSE)
      keep <- which(is.finite(fit$D) & fit$D != 0)
      estimate <- function(scores, V_fit) {
        if (!ncol(scores)) return(numeric(p))
        coefficients <- lm.fit(cbind(Q, scores), y)$coefficients
        drop(V_fit %*% solve(crossprod(V_fit), coefficients[-(1:2)]))
      }
      V_fit <- fit$V[, keep, drop = FALSE]
      # GOFAR reports either the instrument block or the entire design block.
      U_fit <- tail(fit$U[, keep, drop = FALSE], d)
      scores <- Z %*% U_fit %*% diag(fit$D[keep], nrow = length(keep))
      estimates <- list("Factor IV" = estimate(scores, V_fit),
                        Oracle = estimate(Z %*% U %*% diag(singular_values), V))
      index <- index + 1L
      results[[index]] <- do.call(rbind, lapply(names(estimates), function(method) {
        error <- estimates[[method]] - alpha_parallel
        projection_error <- sum(error^2)
        full_error <- vapply(gaps, function(gap) sum((error - gap * direction)^2), numeric(1))
        data.frame(design, n, replicate, method, rho = gaps, rank = if (method == "Oracle") rank else length(keep),
                   projection_error, full_error, paired_difference = full_error - projection_error)
      }))
    }
  }
  do.call(rbind, results)
}

results <- rbind(
  run_design("varying", c(100, 200, 500, 1000), 20, 60, c(3, 2, 1.5),
             c(1, -0.75, 0.5), c(0, 0.5, 1)),
  run_design("fixed", c(100, 250, 600, 1500), 12, 36, c(3, 2),
             c(1, -0.6), 0.8)
)
oracle <- subset(results, method == "Oracle")
stopifnot(max(abs(oracle$paired_difference - oracle$rho^2)) < 1e-10)
write.csv(results, file.path(out, "replicate_errors.csv"), row.names = FALSE)
groups <- split(results, results[c("design", "n", "method", "rho")], drop = TRUE)
summary <- do.call(rbind, lapply(groups, function(rows) {
  metrics <- rows[c("projection_error", "full_error", "paired_difference")]
  se <- vapply(metrics, sd, numeric(1)) / sqrt(nrow(rows))
  names(se) <- paste0(names(se), "_se")
  cbind(rows[1, c("design", "n", "method", "rho")], as.list(colMeans(metrics)), as.list(se))
}))
write.csv(summary, file.path(out, "identification_gap_summary.csv"), row.names = FALSE)

pdf(file.path(out, "identification_gap.pdf"), width = 9, height = 4)
par(mfrow = c(1, 2))
for (design in c("varying", "fixed")) {
  rows <- summary[summary$design == design & summary$method == "Factor IV", ]
  rows <- rows[order(rows$n), ]
  sizes <- sort(unique(rows$n))
  gaps <- sort(unique(rows$rho))
  curves <- cbind(rows$projection_error[match(sizes, rows$n)],
                  vapply(gaps, function(gap) rows$full_error[rows$rho == gap], numeric(length(sizes))))
  matplot(sizes, curves, type = "b", log = "x", xlab = "Sample size",
          ylab = "Mean squared Euclidean error",
          main = if (design == "varying") "Varying gap" else "Fixed non-aligned effect")
  legend("topright", c("Projection", paste("Full effect, rho =", gaps)),
         col = seq_len(ncol(curves)), pch = as.character(seq_len(ncol(curves))),
         lty = seq_len(ncol(curves)), bty = "n")
}
invisible(dev.off())
