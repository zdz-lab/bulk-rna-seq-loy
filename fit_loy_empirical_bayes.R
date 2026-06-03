#!/usr/bin/env Rscript

# Fast empirical Bayes LOY estimator from male bulk RNA-seq.


Y_GENES <- c("DDX3Y", "EIF1AY", "KDM5D", "RPS4Y1", "UTY")
AUTOSOMAL_GENES <- c(
  "IFITM2", "FTH1", "SRGN", "RPLP1", "SPI1",
  "NCF2", "RPS25", "RPL27", "FOSL2", "UBL7"
)
X_NONPAR_GENES <- c("TMSB4X", "SAT1", "ALAS2", "PLP2", "IL2RG")
BASE_COVARIATES <- c("age", paste0("PC", 1:5), paste0("InfCov", 1:10))
PREDICTOR_COLUMNS <- c(BASE_COVARIATES, AUTOSOMAL_GENES, X_NONPAR_GENES)

parse_args <- function() {
  args <- commandArgs(trailingOnly = TRUE)
  opts <- list(
    input = "example_input.tsv",
    output = "LOY_eb_estimates_R.tsv",
    validation_output = "LOY_eb_validation_R.txt",
    plot_output = "LOY_eb_observed_vs_estimated_R.png",
    expression_scale = "log2",
    log2_pseudocount = 1,
    prior_rate = 20,
    reference_quantile = 0.95,
    iterations = 4,
    ridge = 1,
    cov_shrinkage = 0.5,
    lambda_max = 2,
    grid_size = 4001
  )
  if (length(args) == 0) return(opts)
  i <- 1
  while (i <= length(args)) {
    key <- sub("^--", "", args[[i]])
    key <- gsub("-", "_", key)
    if (!startsWith(args[[i]], "--") || i == length(args)) {
      stop("Arguments must be provided as --key value")
    }
    opts[[key]] <- args[[i + 1]]
    i <- i + 2
  }
  numeric_keys <- c(
    "log2_pseudocount", "prior_rate", "reference_quantile", "iterations",
    "ridge", "cov_shrinkage", "lambda_max", "grid_size"
  )
  for (key in numeric_keys) {
    opts[[key]] <- as.numeric(opts[[key]])
  }
  opts$iterations <- as.integer(opts$iterations)
  opts$grid_size <- as.integer(opts$grid_size)
  opts
}

require_columns <- function(dat, cols) {
  missing <- setdiff(cols, colnames(dat))
  if (length(missing) > 0) {
    stop("Missing required columns: ", paste(missing, collapse = ", "))
  }
}

pinv <- function(x, tol = sqrt(.Machine$double.eps)) {
  sv <- svd(x)
  keep <- sv$d > tol * max(dim(x)) * max(sv$d)
  if (!any(keep)) return(matrix(0, nrow = ncol(x), ncol = nrow(x)))
  sv$v[, keep, drop = FALSE] %*%
    (t(sv$u[, keep, drop = FALSE]) / sv$d[keep])
}

transform_expression <- function(dat, expression_scale, pseudocount) {
  expression_cols <- c(Y_GENES, AUTOSOMAL_GENES, X_NONPAR_GENES)
  if (expression_scale == "log2") return(dat)
  if (expression_scale != "deseq2-normalized") {
    stop("--expression-scale must be 'log2' or 'deseq2-normalized'")
  }
  if (pseudocount < 0) stop("--log2-pseudocount must be non-negative")
  values <- as.matrix(dat[, expression_cols])
  if (any(values + pseudocount <= 0)) {
    stop("Expression values plus pseudocount must be positive for log2 transform")
  }
  dat[, expression_cols] <- log2(values + pseudocount)
  dat
}

make_design <- function(dat, predictor_cols) {
  x <- as.matrix(dat[, predictor_cols])
  x_scaled <- scale(x)
  x_scaled[, attr(x_scaled, "scaled:scale") == 0] <- 0
  cbind(intercept = 1, x_scaled)
}

ridge_predict <- function(x_design, y, fit_mask, ridge) {
  x_fit <- x_design[fit_mask, , drop = FALSE]
  y_fit <- y[fit_mask]
  penalty <- diag(ridge, ncol(x_design))
  penalty[1, 1] <- 0
  beta <- pinv(crossprod(x_fit) + penalty) %*% crossprod(x_fit, y_fit)
  as.vector(x_design %*% beta)
}

fit_y_residuals <- function(dat, x_design, fit_mask, ridge) {
  residuals <- matrix(0, nrow(dat), length(Y_GENES))
  colnames(residuals) <- Y_GENES
  for (j in seq_along(Y_GENES)) {
    y <- dat[[Y_GENES[[j]]]]
    residuals[, j] <- y - ridge_predict(x_design, y, fit_mask, ridge)
  }
  residuals
}

y_deficit_score <- function(residuals, reference_mask, cov_shrinkage) {
  center <- apply(residuals[reference_mask, , drop = FALSE], 2, median)
  centered <- sweep(residuals, 2, center, "-")
  sample_cov <- cov(centered[reference_mask, , drop = FALSE])
  diag_cov <- diag(diag(sample_cov), nrow(sample_cov), ncol(sample_cov))
  shrinkage <- min(max(cov_shrinkage, 0), 1)
  sigma <- (1 - shrinkage) * sample_cov + shrinkage * diag_cov
  sigma <- sigma + diag(1e-6, nrow(sigma))
  inv_sigma <- pinv(sigma)
  one <- rep(1, length(Y_GENES))
  denominator <- as.numeric(t(one) %*% inv_sigma %*% one)
  weights <- as.vector(inv_sigma %*% one / denominator)
  score <- -as.vector(centered %*% inv_sigma %*% one) / denominator
  score_se <- sqrt(1 / denominator)
  list(score = score, score_se = score_se, weights = weights, sigma = sigma)
}

fit_deficit_model <- function(dat, reference_quantile, iterations, ridge, cov_shrinkage) {
  x_design <- make_design(dat, PREDICTOR_COLUMNS)
  reference_mask <- rep(TRUE, nrow(dat))
  residuals <- NULL
  score_fit <- NULL

  for (iter in seq_len(max(iterations, 1))) {
    residuals <- fit_y_residuals(dat, x_design, reference_mask, ridge)
    score_fit <- y_deficit_score(residuals, reference_mask, cov_shrinkage)
    if (reference_quantile >= 1) {
      reference_mask <- rep(TRUE, nrow(dat))
    } else {
      reference_mask <- score_fit$score <= as.numeric(quantile(score_fit$score, reference_quantile))
    }
  }

  residuals <- fit_y_residuals(dat, x_design, reference_mask, ridge)
  score_fit <- y_deficit_score(residuals, reference_mask, cov_shrinkage)
  list(
    score = score_fit$score,
    score_se = score_fit$score_se,
    weights = score_fit$weights,
    sigma = score_fit$sigma,
    residuals = residuals,
    reference_mask = reference_mask
  )
}

weighted_quantile <- function(grid, weight, prob) {
  grid[which(cumsum(weight) >= prob)[1]]
}

posterior_from_scores <- function(score, score_se, prior_rate, lambda_max, grid_size) {
  grid <- seq(0, lambda_max, length.out = grid_size)
  rows <- vector("list", length(score))
  loy_grid <- 1 - 2^(-grid)

  for (i in seq_along(score)) {
    log_weight <- -0.5 * ((score[[i]] - grid) / score_se)^2 - prior_rate * grid
    log_weight <- log_weight - max(log_weight)
    weight <- exp(log_weight)
    weight <- weight / sum(weight)

    lambda_mean <- sum(weight * grid)
    lambda_median <- weighted_quantile(grid, weight, 0.5)
    lambda_lower <- weighted_quantile(grid, weight, 0.025)
    lambda_upper <- weighted_quantile(grid, weight, 0.975)
    lambda_sd <- sqrt(sum(weight * (grid - lambda_mean)^2))

    loy_mean <- sum(weight * loy_grid)
    rows[[i]] <- data.frame(
      lambda_score = score[[i]],
      lambda_posterior_mean = lambda_mean,
      lambda_posterior_sd = lambda_sd,
      lambda_posterior_median = lambda_median,
      lambda_posterior_lower95 = lambda_lower,
      lambda_posterior_upper95 = lambda_upper,
      LOY_estimate_fraction = loy_mean,
      LOY_estimate_percent = 100 * loy_mean,
      LOY_median_fraction = 1 - 2^(-lambda_median),
      LOY_lower95_fraction = 1 - 2^(-lambda_lower),
      LOY_upper95_fraction = 1 - 2^(-lambda_upper),
      LOY_lower95_percent = 100 * (1 - 2^(-lambda_lower)),
      LOY_upper95_percent = 100 * (1 - 2^(-lambda_upper))
    )
  }

  do.call(rbind, rows)
}

auc_score <- function(scores, labels) {
  labels <- as.logical(labels)
  n_pos <- sum(labels)
  n_neg <- sum(!labels)
  if (n_pos == 0 || n_neg == 0) return(NA_real_)
  ranks <- rank(scores, ties.method = "average")
  (sum(ranks[labels]) - n_pos * (n_pos + 1) / 2) / (n_pos * n_neg)
}


main <- function() {
  opts <- parse_args()
  if (opts$prior_rate <= 0) stop("--prior-rate must be positive")
  if (opts$lambda_max <= 0) stop("--lambda-max must be positive")
  if (opts$grid_size < 100) stop("--grid-size must be at least 100")

  raw_dat <- read.delim(opts$input, check.names = FALSE)
  require_columns(raw_dat, c("ID", Y_GENES, PREDICTOR_COLUMNS))
  model_dat <- transform_expression(
    raw_dat,
    expression_scale = opts$expression_scale,
    pseudocount = opts$log2_pseudocount
  )

  fit <- fit_deficit_model(
    model_dat,
    reference_quantile = opts$reference_quantile,
    iterations = opts$iterations,
    ridge = opts$ridge,
    cov_shrinkage = opts$cov_shrinkage
  )
  estimates <- posterior_from_scores(
    fit$score,
    score_se = fit$score_se,
    prior_rate = opts$prior_rate,
    lambda_max = opts$lambda_max,
    grid_size = opts$grid_size
  )
  estimates <- cbind(ID = raw_dat$ID, estimates)
  estimates$baseline_reference_sample <- fit$reference_mask
  for (j in seq_along(Y_GENES)) {
    estimates[[paste0(Y_GENES[[j]], "_residual")]] <- fit$residuals[, j]
  }

  write.table(
    estimates,
    file = opts$output,
    sep = "\t",
    quote = FALSE,
    row.names = FALSE
  )
  message("Wrote estimates to ", opts$output)
}

main()
