# helper for NULL names
`%||%` <- function(a, b) if (!is.null(a)) a else b

estimate_alpha_naive <- function(X, Y, Q = NULL,
                                 p_adj_method = "BH",
                                 alpha_level = 0.05) {
  # Ensure proper structures
  X <- as.matrix(X)
  Y <- as.numeric(Y)
  if (!is.null(Q)) {
    Q <- as.data.frame(Q)
  }
  
  n <- nrow(X)
  d <- ncol(X)
  
  if (length(Y) != n) {
    stop("Y must have the same number of rows as X.")
  }
  if (!is.null(Q) && nrow(Q) != n) {
    stop("Q must have the same number of rows as X.")
  }
  
  # Storage for results
  est   <- numeric(d)
  se    <- numeric(d)
  pval  <- numeric(d)
  
  for (j in seq_len(d)) {
    df <- data.frame(
      y = Y,
      x = X[, j]
    )
    if (!is.null(Q)) {
      df <- cbind(df, Q)
    }
    
    fit <- lm(y ~ ., data = df)
    sm  <- summary(fit)
    
    # Coefficient for x (first predictor after intercept)
    # name is exactly "x" because we called the column x
    coef_x <- sm$coefficients["x", ]
    
    est[j]  <- coef_x["Estimate"]
    se[j]   <- coef_x["Std. Error"]
    pval[j] <- coef_x["Pr(>|t|)"]
  }
  
  # Multiple testing correction across all X_j
  p_adj <- p.adjust(pval, method = p_adj_method)
  
  # Zero out non-significant effects
  est_shrunk <- ifelse(p_adj < alpha_level, est, 0)
  
  # Build result table
  res <- data.frame(
    variable    = colnames(X) %||% paste0("X", seq_len(d)),
    alpha_hat   = est,
    se          = se,
    p_value     = pval,
    p_adj       = p_adj,
    alpha_hat_shrunk = est_shrunk,
    significant = p_adj < alpha_level
  )
  
  res
}




estimate_alpha_naive_deseq2 <- function(X, Q, y, alpha_level = 0.05) {
  # X: n x d count matrix (samples x features)
  # Q: n x c matrix/data.frame of observed confounders
  # y: length-n vector (numeric or factor) – outcome / exposure of interest
  # alpha_level: FDR threshold for significance (on padj)
  #
  # Returns:
  #  - alpha_naive: length-d vector of estimated effects (0 if not significant)
  #  - pval: length-d vector of raw p-values
  #  - padj: length-d vector of adjusted p-values
  #  - res_df: full DESeq2 result table (with feature IDs)
  
  if (!is.matrix(X)) X <- as.matrix(X)
  
  n <- nrow(X)
  d <- ncol(X)
  
  # -----------------------------
  # 1. Build DESeq2 dataset
  # -----------------------------
  # Confounders Q as data.frame with clean names
  Q_df <- as.data.frame(Q)
  
  # Outcome / exposure of interest
  col_df <- cbind(Q_df, y = y)
  rownames(col_df) <- paste0("sample_", seq_len(n))
  
  # Count matrix must be features x samples
  countData <- t(round(X))
  rownames(countData) <- paste0("feat_", seq_len(d))
  colnames(countData) <- rownames(col_df)
  
  # Build design: ~ Q1 + Q2 + ... + y
  q_terms <- colnames(Q_df)
  design_formula <- as.formula(
    paste("~", paste(c(q_terms, "y"), collapse = " + "))
  )
  
  dds <- DESeq2::DESeqDataSetFromMatrix(
    countData = countData,
    colData   = col_df,
    design    = design_formula
  )
  
  # -----------------------------
  # 2. Fit NB GLM via DESeq2
  # -----------------------------
  dds <- DESeq2::DESeq(
    dds,
    test    = "Wald",
    fitType = "local",
    sfType  = "poscounts"
  )
  
  # Identify the coefficient corresponding to 'y'
  coef_names <- DESeq2::resultsNames(dds)
  y_coef_name <- grep("^y", coef_names, value = TRUE)[1]
  if (is.na(y_coef_name)) {
    stop("Could not find a coefficient corresponding to 'y' in resultsNames(dds).")
  }
  
  res <- DESeq2::results(dds, name = y_coef_name, cooksCutoff = FALSE)
  res_df <- as.data.frame(res)
  res_df$feature_id <- rownames(res_df)
  
  # -----------------------------
  # 3. Extract effects and significance
  # -----------------------------
  # Use log2FoldChange as the effect of y on each feature
  alpha_hat <- res_df$log2FoldChange
  pval <- res_df$pvalue
  padj <- res_df$padj
  
  # Replace NA padj with 1 (definitely not significant)
  padj_clean <- ifelse(is.na(padj), 1, padj)
  
  # Set non-significant effects to 0
  alpha_naive <- alpha_hat
  alpha_naive[padj_clean > alpha_level] <- 0
  
  # -----------------------------
  # 4. Return structured output
  # -----------------------------
  list(
    alpha_naive = alpha_naive,
    pval        = pval,
    padj        = padj,
    res_df      = res_df
  )
}



# Fit the same ridge objective for all count features. The control-only fit
# supplies working dispersions inside each training fold.
ridge_nb <- function(X, Q, Z, offset, folds) {
  design <- cbind(1, Q, Z)
  controls <- seq_len(ncol(Q) + 1L)
  penalty <- as.numeric(seq_len(ncol(design)) > length(controls))
  grid <- c(3, 1, 0.3, 0.1, 0.03, 0.01)
  softplus <- function(x) pmax(x, 0) + log1p(exp(-abs(x)))
  loss <- function(y, eta, theta) {
    t <- sweep(eta, 2L, log(theta), "-")
    y * softplus(-t) + sweep(softplus(t), 2L, theta, "*")
  }

  fit_path <- function(train, grid, test = NULL) {
    A <- design[train, , drop = FALSE]
    y <- X[train, , drop = FALSE]
    o <- offset[train, , drop = FALSE]
    q <- A[, controls, drop = FALSE]
    baseline <- vapply(seq_len(ncol(y)), function(j) {
      glm.fit(q, y[, j], offset = o[, j], family = poisson())$coefficients
    }, numeric(length(controls)))
    mu <- exp(q %*% baseline + o)
    overdispersion <- colSums((y - mu)^2 - y) / colSums(mu^2)
    theta <- 1 / pmin(pmax(overdispersion, 0.01), 5)
    b <- matrix(0, ncol(A), ncol(y))
    b[controls, ] <- baseline
    validation <- numeric(length(grid))

    for (i in seq_along(grid)) {
      lambda <- grid[i]
      objective <- function(parameter) {
        coefficients <- matrix(parameter, ncol(A))
        sum(loss(y, A %*% coefficients + o, theta)) / nrow(A) +
          lambda * sum(penalty * coefficients^2) / 2
      }
      gradient <- function(parameter) {
        coefficients <- matrix(parameter, ncol(A))
        t <- sweep(A %*% coefficients + o, 2L, log(theta), "-")
        residual <- sweep(plogis(t), 2L, theta, "*") - y * plogis(-t)
        c(crossprod(A, residual) / nrow(A) + lambda * penalty * coefficients)
      }
      fit <- optim(c(b), objective, gradient, method = "L-BFGS-B",
                   control = list(maxit = 250L, factr = 1e8))
      b <- matrix(fit$par, ncol(A))
      if (!is.null(test)) {
        validation[i] <- sum(loss(X[test, , drop = FALSE],
                                  design[test, , drop = FALSE] %*% b + offset[test, , drop = FALSE], theta))
      } else if (fit$convergence != 0L) {
        warning("Final NB ridge fit: ", fit$message)
      }
    }
    if (is.null(test)) b[-controls, , drop = FALSE] else validation
  }

  validation <- vapply(sort(unique(folds)), function(fold) {
    fit_path(folds != fold, grid, folds == fold)
  }, numeric(length(grid)))
  fit_path(rep(TRUE, nrow(X)), grid[which.min(rowSums(validation))])
}

ridge_gaussian <- function(X, Q, Z, folds) {
  fit <- glmnet::cv.glmnet(cbind(Q, Z), X, family = "mgaussian", alpha = 0,
                           foldid = folds, penalty.factor = c(rep(0, ncol(Q)), rep(1, ncol(Z))))
  vapply(coef(fit, s = "lambda.min"), function(b) {
    tail(as.numeric(b), ncol(Z))
  }, numeric(ncol(Z)))
}

# Start both second stages from an orthonormal basis of their fitted maps.
iv_exposure_map <- function(B, Z, rank_cap) {
  decomposition <- svd(B, nu = 0)
  tolerance <- max(dim(B)) * max(decomposition$d) * .Machine$double.eps
  r <- min(rank_cap, sum(decomposition$d > tolerance))
  V <- decomposition$v[, seq_len(r), drop = FALSE]
  list(V = V, scores = Z %*% B %*% V)
}

iv_effect <- function(map, y, Q) {
  r <- ncol(map$V)
  if (!r) return(numeric(nrow(map$V)))
  fit <- lm.fit(cbind(map$scores, 1, Q), y)
  if (fit$rank < ncol(fit$qr$qr)) stop("Rank-deficient second-stage design.")
  drop(map$V %*% head(fit$coefficients, r))
}

iv_screening_fit <- function(map, y, Q, screen = TRUE) {
  rank <- ncol(map$V)
  if (!rank) {
    zero <- numeric(nrow(map$V))
    return(list(unscreened = zero, screened = zero, retained = 0L))
  }
  scores <- map$scores
  fit <- lm(y ~ scores + Q)
  score_coef <- coef(fit)[1L + seq_len(rank)]
  if (anyNA(score_coef)) stop("Rank-deficient second-stage score design.")
  unscreened <- drop(map$V %*% score_coef)
  if (!screen) return(list(unscreened = unscreened))
  coefficient_table <- coef(summary(fit))
  p <- coefficient_table[match(names(score_coef), rownames(coefficient_table)), "Pr(>|t|)"]
  adjusted <- p.adjust(p, method = "BH")
  keep <- !is.na(adjusted) & adjusted <= 0.05
  list(unscreened = unscreened,
       screened = drop(map$V %*% ifelse(keep, score_coef, 0)),
       retained = sum(keep))
}

loading_match <- function(V, B, Z, rank_cap) {
  # Use a one-to-one match of coefficient-map directions. Scores remain in
  # a basis-invariant representation for the outcome regression.
  W <- iv_exposure_map(B, Z, rank_cap)$V
  r <- ncol(V)
  if (ncol(W) < r) return(rep(NA_real_, r))
  cosine <- abs(crossprod(V, W))
  orders <- as.matrix(expand.grid(rep(list(seq_len(ncol(W))), r)))
  orders <- orders[apply(orders, 1L, function(x) !anyDuplicated(x)), , drop = FALSE]
  objective <- apply(orders, 1L, function(x) sum(cosine[cbind(seq_len(r), x)]))
  cosine[cbind(seq_len(r), orders[which.max(objective), ])]
}

fit_alignment_cases <- function(seed, settings, family, endogeneity, fit_factor, fit_ridge, association,
                                collect_plots = FALSE) {
  confounder <- endogeneity == "confounder"
  count <- family == "NB"
  snr_X <- 5
  snr_Y <- 5
  tem <- 0.5
  if (confounder) {
    snr_X <- 8
    tem <- 0.7
  }
  # Match the arguments actually passed by SimulationStudy.Rmd. Its NB call
  # uses 1:3 despite the earlier diagonal_elements = c(3, 4, 5) assignment.
  sim <- simulate_iv_data(n = settings$n, d = settings$p, m = settings$d,
                          c = if (count) 2L else 3L, k = 3L,
                          diagonal_elements = if (count) 1:3 else 3:5,
                          tem = tem, snr_X = snr_X, snr_Y = snr_Y,
                          disp = if (count) 5 else 2, family = family,
                          endog_mode = endogeneity, seed = seed)
  X <- sim$X
  Q <- sim$Q
  Z <- sim$Z
  V <- t(sim$betaV)
  r <- ncol(V)
  offset <- matrix(log(10), nrow(X), ncol(X))
  # Match the latent log exposure that generated the counts in each branch.
  exposure <- if (family != "NB") X else if (confounder) sim$signal_X - 0.5 else
    sim$signal_X + sim$eps
  alpha_parallel <- drop(sim$alpha)

  # Add effects on features untouched by instruments. This keeps the
  # identifiable factor effect fixed and gives a squared gap of 0.64.
  untouched <- which(colSums(abs(sim$betaV)) == 0)
  alpha_perp <- numeric(ncol(X))
  if (length(untouched) >= 2L) {
    alpha_perp[untouched[1:2]] <- c(1, -1) * 0.8 / sqrt(2)
  } else {
    alpha_perp <- 0.8 * qr.Q(qr(V), complete = TRUE)[, r + 1L]
  }
  true_rank <- qr(sim$beta)$rank
  score_rank <- qr(qr.resid(qr(cbind(1, Q)), Z %*% sim$beta))$rank
  stopifnot(true_rank == r, score_rank == r, max(abs(sim$beta %*% alpha_perp)) < 1e-10)
  kappa <- drop(crossprod(V, alpha_parallel))
  # Keep the original calibrated outcome disturbance and the shared confounder.
  epsilon <- drop(sim$delta)
  if (confounder) epsilon <- epsilon + sqrt(sim$config$tem) * drop(sim$Uc)
  outcome_control <- drop(Q %*% sim$eta)

  set.seed(seed + 2000L)
  folds <- sample(rep(1:3, length.out = nrow(X)))
  B <- list("Factor IV" = fit_factor(X, Q, Z, offset, r, settings),
            "Ridge IV" = fit_ridge(X, Q, Z, offset, folds))
  rank_cap <- if (is.null(settings$fit_rank_cap)) r else settings$fit_rank_cap
  maps <- lapply(B, iv_exposure_map, Z = Z, rank_cap = rank_cap)
  cosines <- lapply(B, function(b) loading_match(V, b, Z, rank_cap))

  cases <- lapply(c("aligned", "partially aligned"), function(alignment) {
    alpha <- alpha_parallel + if (alignment == "partially aligned") alpha_perp else 0
    y <- drop(exposure %*% alpha) + outcome_control + epsilon
    estimates <- lapply(maps, iv_effect, y = y, Q = Q)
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
    reference <- association(X, Q, y)
    associations <- data.frame(seed, family, endogeneity, alignment, feature = seq_len(ncol(X)),
                               reference = reference$label, estimate = reference$effect,
                               adjusted_p = reference$adjusted_p,
                               projection_truth = alpha_parallel, structural_truth = alpha)
    result <- list(factors = factors, metrics = metrics, associations = associations)
    if (collect_plots) {
      fitted <- lapply(maps, function(map) {
        lm.fit(cbind(map$scores, 1, Q), y)$fitted.values
      })
      fitted_B <- lapply(names(B), function(method) {
        W <- maps[[method]]$V
        B[[method]] %*% W %*% t(W)
      })
      names(fitted_B) <- names(B)
      signal <- lapply(names(B), function(method) {
        drop(Z %*% fitted_B[[method]] %*% estimates[[method]])
      })
      names(signal) <- names(B)
      result$plots <- list(y = y, B = sim$beta, signal = drop(Z %*% sim$beta %*% alpha),
                           projection = alpha_parallel, estimated_y = fitted,
                           estimated_B = fitted_B, estimated_signal = signal,
                           estimated_projection = estimates,
                           cv_paths = attr(B[["Factor IV"]], "cv_paths"))
    }
    result
  })
  if (collect_plots) return(setNames(cases, c("aligned", "partially aligned")))
  result <- lapply(names(cases[[1L]]), function(name) {
    do.call(rbind, lapply(cases, function(case) case[[name]]))
  })
  names(result) <- names(cases[[1L]])
  result
}

run_alignment_seed <- function(seed, settings, family, out_dir, fit_factor, fit_ridge, association) {
  mechanisms <- c("confounder", "correlated_error")
  runs <- lapply(mechanisms, function(mode) {
    fit_alignment_cases(seed, settings, family, mode, fit_factor, fit_ridge, association)
  })
  result <- lapply(names(runs[[1L]]), function(name) {
    do.call(rbind, lapply(runs, function(run) run[[name]]))
  })
  names(result) <- names(runs[[1L]])
  result$settings <- settings
  dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
  output <- file.path(out_dir, sprintf("seed_%03d.rds", seed))
  if (file.exists(output)) stop("Result already exists: ", output)
  temporary <- tempfile(tmpdir = out_dir)
  saveRDS(result, temporary)
  if (!file.rename(temporary, output)) stop("Could not save ", output)
  message("Saved ", output)
}

summarize_alignment <- function(out_dir, seeds) {
  runs <- lapply(file.path(out_dir, sprintf("seed_%03d.rds", seeds)), readRDS)
  stopifnot(all(vapply(runs, function(x) identical(x$settings, runs[[1L]]$settings), logical(1))))
  if (!all(vapply(runs, function(result) identical(result$settings$design, "original_notebook"), logical(1)))) {
    stop("Use a results directory containing runs from the original-notebook design.")
  }
  bind <- function(name) do.call(rbind, lapply(runs, function(result) result[[name]]))
  metrics <- bind("metrics")
  factors <- bind("factors")
  associations <- bind("associations")
  case_groups <- c("family", "endogeneity", "alignment")
  groups <- c(case_groups, "method")
  mse <- aggregate(metrics[c("factor_mse", "projection_mse", "full_mse")], metrics[groups], mean)
  summary <- mse
  error_columns <- c("factor_mse", "projection_mse", "full_mse")
  summary[error_columns] <- lapply(summary[error_columns], sqrt)
  names(summary)[match(error_columns, names(summary))] <- c("factor_rmse", "projection_rmse", "full_rmse")
  diagnostics <- aggregate(cbind(rank = metrics$rank,
                                  true_rank = metrics$true_rank,
                                  instrument_score_rank = metrics$instrument_score_rank,
                                  full_rank_rate = as.numeric(metrics$rank == metrics$true_rank),
                                  over_rank_rate = as.numeric(metrics$rank > metrics$true_rank),
                                  zero_rank_rate = as.numeric(metrics$rank == 0),
                                  gap_squared = metrics$gap_squared), metrics[groups], mean)
  summary <- merge(summary, diagnostics, by = groups)
  factors$bias <- factors$estimate - factors$truth
  factors$squared_error <- factors$bias^2
  factor_groups <- c(groups, "factor")
  directional <- aggregate(factors[c("truth", "bias", "squared_error", "loading_cosine")],
                            factors[factor_groups],
                            function(x) if (any(is.finite(x))) mean(x, na.rm = TRUE) else NA_real_)
  directional$rmse <- sqrt(directional$squared_error)
  directional$squared_error <- NULL

  left <- metrics[metrics$method == "Factor IV", ]
  right <- metrics[metrics$method == "Ridge IV", ]
  keys <- c("seed", case_groups)
  pairs <- merge(left, right, by = keys)
  paired <- do.call(rbind, lapply(c("factor_mse", "projection_mse", "full_mse"), function(metric) {
    delta <- pairs[[paste0(metric, ".x")]] - pairs[[paste0(metric, ".y")]]
    means <- aggregate(list(factor_iv_minus_ridge = delta), pairs[case_groups], mean)
    means$mcse <- aggregate(list(delta), pairs[case_groups],
                            function(x) sd(x) / sqrt(length(x)))[[length(case_groups) + 1L]]
    means$metric <- metric
    means
  }))
  tables <- list(method_summary = summary, factor_summary = directional,
                 paired_iv_comparison = paired, replicate_metrics = metrics,
                 factor_estimates = factors, association_reference = associations)
  if ("screened_projection_mse" %in% names(metrics)) {
    variants <- do.call(rbind, lapply(c("unscreened", "screened"), function(variant) {
      prefix <- if (variant == "screened") "screened_" else ""
      data.frame(metrics[groups], reconstruction = variant,
                 projection_mse = metrics[[paste0(prefix, "projection_mse")]],
                 factor_mse = metrics[[paste0(prefix, "factor_mse")]],
                 retained_directions = if (variant == "screened") metrics$screened_rank else metrics$rank)
    }))
    comparison <- aggregate(cbind(projection_mse, factor_mse, retained_directions) ~
                              family + endogeneity + alignment + method + reconstruction,
                            variants, mean)
    comparison$projection_rmse <- sqrt(comparison$projection_mse)
    comparison$factor_rmse <- sqrt(comparison$factor_mse)
    tables$screening_comparison <- comparison
  }
  for (name in names(tables)) write.csv(tables[[name]], file.path(out_dir, paste0(name, ".csv")),
                                        row.names = FALSE)

  pdf(file.path(out_dir, "association_reference.pdf"), width = 9, height = 8)
  par(mfrow = c(2, 2))
  for (mode in unique(associations$endogeneity)) {
    for (condition in unique(associations$alignment)) {
      a <- associations[associations$seed == min(seeds) &
                          associations$endogeneity == mode & associations$alignment == condition, ]
      heading <- paste(gsub("_", " ", mode), condition, sep = ": ")
      if (any(is.finite(a$estimate))) {
        plot(a$projection_truth, a$estimate, main = heading, pch = 16, cex = 0.6,
             xlab = "True instrument-aligned feature effect", ylab = a$reference[1L])
      } else {
        plot.new()
        title(main = heading)
        text(0.5, 0.5, "DESeq2 unavailable")
      }
    }
  }
  invisible(dev.off())
  print(summary, row.names = FALSE)
}

alignment_script_args <- function(args, family) {
  if (length(args) != 1L) stop("Supply one argument: the simulation seed.")
  seed <- as.integer(args[1L])
  stopifnot(!is.na(seed), seed > 0L)
  settings <- list(n = 200, p = 100, d = 40, design = "original_notebook",
                   factor_controls = "SimulationStudy.Rmd",
                   fit_rank_cap = if (family == "Linear") 5L else 8L)
  out_dir <- file.path("Simulation", "alignment_results_notebook_ranks", family)
  if (file.exists(file.path(out_dir, sprintf("seed_%03d.rds", seed)))) {
    stop("Result already exists for seed ", seed, " in ", out_dir)
  }
  list(seed = seed, out_dir = out_dir, settings = settings)
}
