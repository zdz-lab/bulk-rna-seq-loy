#!/usr/bin/env Rscript

# Hierarchical Bayesian LOY estimator with:
#   - Reference-vs-LOY mixture prior on latent lambda.
#   - Control-gene factor adjustment from unsupervised PCA of control residuals.


Y_GENES <- c("DDX3Y", "EIF1AY", "KDM5D", "RPS4Y1", "UTY")
AUTOSOMAL_GENES <- c(
  "IFITM2", "FTH1", "SRGN", "RPLP1", "SPI1",
  "NCF2", "RPS25", "RPL27", "FOSL2", "UBL7"
)
X_NONPAR_GENES <- c("TMSB4X", "SAT1", "ALAS2", "PLP2", "IL2RG")
CONTROL_GENES <- c(AUTOSOMAL_GENES, X_NONPAR_GENES)
BASE_COVARIATES <- c("age", paste0("PC", 1:5), paste0("InfCov", 1:10))

parse_args <- function() {
  args <- commandArgs(trailingOnly = TRUE)
  opts <- list(
    input = "example_input.tsv",
    stan_file = "loy_mixture_pca_factor.stan",
    output = "LOY_mixture_pca_stan_estimates.tsv",
    validation_output = "LOY_mixture_pca_stan_validation.txt",
    plot_output = "LOY_mixture_pca_stan_observed_vs_estimated.png",
    loadings_output = "LOY_mixture_pca_control_factor_loadings.tsv",
    fit_rds = "LOY_mixture_pca_stan_fit.rds",
    expression_scale = "log2",
    log2_pseudocount = 1,
    n_control_factors = 3,
    ref_lambda_rate = 100,
    loy_lambda_rate = 10,
    mix_prior_prob = 0.10,
    mix_intercept_prior_sd = 1.0,
    mix_age_slope_prior_sd = 0.5,
    nu_y = 4,
    beta_prior_sd = 0.5,
    factor_beta_prior_sd = 0.5,
    intercept_prior_sd = 2,
    sensitivity_prior_sd = 0.25,
    chains = 4,
    iter = 2000,
    warmup = 1000,
    seed = 20260501,
    cores = 2,
    adapt_delta = 0.97,
    max_treedepth = 13,
    sample_size = 0,
    sample_seed = 1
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
    "log2_pseudocount", "n_control_factors", "ref_lambda_rate",
    "loy_lambda_rate", "mix_prior_prob", "mix_intercept_prior_sd",
    "mix_age_slope_prior_sd", "nu_y", "beta_prior_sd",
    "factor_beta_prior_sd", "intercept_prior_sd",
    "sensitivity_prior_sd", "chains", "iter", "warmup", "seed",
    "cores", "adapt_delta", "max_treedepth", "sample_size", "sample_seed"
  )
  for (key in numeric_keys) {
    opts[[key]] <- as.numeric(opts[[key]])
  }
  int_keys <- c(
    "n_control_factors", "chains", "iter", "warmup", "seed",
    "cores", "max_treedepth", "sample_size", "sample_seed"
  )
  for (key in int_keys) {
    opts[[key]] <- as.integer(opts[[key]])
  }
  opts
}

require_columns <- function(dat, cols) {
  missing <- setdiff(cols, colnames(dat))
  if (length(missing) > 0) {
    stop("Missing required columns: ", paste(missing, collapse = ", "))
  }
}

transform_expression <- function(dat, expression_scale, pseudocount) {
  expression_cols <- c(Y_GENES, CONTROL_GENES)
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

make_design <- function(dat) {
  x <- as.matrix(dat[, BASE_COVARIATES])
  x_scaled <- scale(x)
  scale_values <- attr(x_scaled, "scaled:scale")
  if (any(scale_values == 0)) {
    x_scaled[, scale_values == 0] <- 0
  }
  cbind(intercept = 1, x_scaled)
}

control_residual_pca <- function(dat, x_design, n_factors) {
  controls <- as.matrix(dat[, CONTROL_GENES])
  residuals <- matrix(0, nrow(dat), length(CONTROL_GENES))
  colnames(residuals) <- CONTROL_GENES
  for (g in seq_along(CONTROL_GENES)) {
    fit <- lm.fit(x_design, controls[, g])
    residuals[, g] <- fit$residuals
  }
  pc <- prcomp(residuals, center = TRUE, scale. = TRUE)
  n_factors <- min(n_factors, ncol(pc$x))
  scores <- pc$x[, seq_len(n_factors), drop = FALSE]
  scores <- scale(scores)
  loadings <- pc$rotation[, seq_len(n_factors), drop = FALSE]
  colnames(scores) <- paste0("control_factor", seq_len(n_factors))
  colnames(loadings) <- paste0("control_factor", seq_len(n_factors))
  list(
    scores = scores,
    loadings = loadings,
    variance_explained = summary(pc)$importance["Proportion of Variance", seq_len(n_factors)]
  )
}

summarize_draws <- function(draw_matrix) {
  data.frame(
    mean = colMeans(draw_matrix),
    sd = apply(draw_matrix, 2, sd),
    median = apply(draw_matrix, 2, median),
    lower95 = apply(draw_matrix, 2, quantile, probs = 0.025, names = FALSE),
    upper95 = apply(draw_matrix, 2, quantile, probs = 0.975, names = FALSE)
  )
}

auc_score <- function(scores, labels) {
  labels <- as.logical(labels)
  n_pos <- sum(labels)
  n_neg <- sum(!labels)
  if (n_pos == 0 || n_neg == 0) return(NA_real_)
  ranks <- rank(scores, ties.method = "average")
  (sum(ranks[labels]) - n_pos * (n_pos + 1) / 2) / (n_pos * n_neg)
}

format_param_summary <- function(summary_matrix, names) {
  sprintf(
    "  %s: mean=%.3f, lower95=%.3f, upper95=%.3f",
    names,
    summary_matrix[, "mean"],
    summary_matrix[, "2.5%"],
    summary_matrix[, "97.5%"]
  )
}


main <- function() {
  opts <- parse_args()
  if (!requireNamespace("rstan", quietly = TRUE)) {
    stop("Package 'rstan' is required for the mixture/PCA-factor Stan model")
  }
  if (opts$ref_lambda_rate <= 0 || opts$loy_lambda_rate <= 0) {
    stop("Mixture component lambda rates must be positive")
  }
  if (opts$ref_lambda_rate <= opts$loy_lambda_rate) {
    stop("--ref-lambda-rate should be larger than --loy-lambda-rate")
  }
  if (opts$mix_prior_prob <= 0 || opts$mix_prior_prob >= 1) {
    stop("--mix-prior-prob must be between 0 and 1")
  }
  if (opts$n_control_factors < 1) {
    stop("--n-control-factors must be at least 1")
  }

  raw_dat <- read.delim(opts$input, check.names = FALSE)
  require_columns(raw_dat, c("ID", Y_GENES, CONTROL_GENES, BASE_COVARIATES))

  if (opts$sample_size > 0 && opts$sample_size < nrow(raw_dat)) {
    set.seed(opts$sample_seed)
    keep <- sort(sample(seq_len(nrow(raw_dat)), opts$sample_size))
    raw_dat <- raw_dat[keep, , drop = FALSE]
    message("Using a random subset of ", nrow(raw_dat), " samples")
  }

  model_dat <- transform_expression(
    raw_dat,
    expression_scale = opts$expression_scale,
    pseudocount = opts$log2_pseudocount
  )
  y <- as.matrix(model_dat[, Y_GENES])
  x <- make_design(model_dat)
  pca_fit <- control_residual_pca(model_dat, x, opts$n_control_factors)
  age_scaled <- as.vector(scale(model_dat$age))
  age_scaled[is.na(age_scaled)] <- 0

  stan_data <- list(
    N = nrow(model_dat),
    J = length(Y_GENES),
    K = ncol(x),
    L = ncol(pca_fit$scores),
    Y = y,
    X = x,
    F = pca_fit$scores,
    y_mean = colMeans(y),
    age_std = age_scaled,
    ref_lambda_rate = opts$ref_lambda_rate,
    loy_lambda_rate = opts$loy_lambda_rate,
    mix_prior_logit = qlogis(opts$mix_prior_prob),
    mix_intercept_prior_sd = opts$mix_intercept_prior_sd,
    mix_age_slope_prior_sd = opts$mix_age_slope_prior_sd,
    nu_y = opts$nu_y,
    beta_prior_sd = opts$beta_prior_sd,
    factor_beta_prior_sd = opts$factor_beta_prior_sd,
    intercept_prior_sd = opts$intercept_prior_sd,
    sensitivity_prior_sd = opts$sensitivity_prior_sd
  )

  loadings <- data.frame(gene = rownames(pca_fit$loadings), pca_fit$loadings)
  write.table(
    loadings,
    file = opts$loadings_output,
    sep = "\t",
    quote = FALSE,
    row.names = FALSE
  )

  rstan::rstan_options(auto_write = TRUE)
  options(mc.cores = opts$cores)
  stan_model <- rstan::stan_model(file = opts$stan_file)
  fit <- rstan::sampling(
    stan_model,
    data = stan_data,
    chains = opts$chains,
    iter = opts$iter,
    warmup = opts$warmup,
    seed = opts$seed,
    cores = opts$cores,
    control = list(
      adapt_delta = opts$adapt_delta,
      max_treedepth = opts$max_treedepth
    )
  )

  draws <- rstan::extract(
    fit,
    pars = c(
      "lambda", "loy_fraction", "mixture_prob_loy_prior",
      "posterior_component_loy"
    )
  )
  lambda_summary <- summarize_draws(draws$lambda)
  loy_summary <- summarize_draws(draws$loy_fraction)
  prior_mix_summary <- summarize_draws(draws$mixture_prob_loy_prior)
  posterior_component_summary <- summarize_draws(draws$posterior_component_loy)

  estimates <- data.frame(
    ID = raw_dat$ID,
    lambda_posterior_mean = lambda_summary$mean,
    lambda_posterior_sd = lambda_summary$sd,
    lambda_posterior_median = lambda_summary$median,
    lambda_posterior_lower95 = lambda_summary$lower95,
    lambda_posterior_upper95 = lambda_summary$upper95,
    LOY_estimate_fraction = loy_summary$mean,
    LOY_estimate_percent = 100 * loy_summary$mean,
    LOY_median_fraction = loy_summary$median,
    LOY_lower95_fraction = loy_summary$lower95,
    LOY_upper95_fraction = loy_summary$upper95,
    LOY_lower95_percent = 100 * loy_summary$lower95,
    LOY_upper95_percent = 100 * loy_summary$upper95,
    mixture_prior_LOY_component_prob_mean = prior_mix_summary$mean,
    posterior_LOY_component_prob_mean = posterior_component_summary$mean
  )
  estimates <- cbind(estimates, as.data.frame(pca_fit$scores))

  write.table(
    estimates,
    file = opts$output,
    sep = "\t",
    quote = FALSE,
    row.names = FALSE
  )
  saveRDS(
    list(
      fit = fit,
      stan_data = stan_data,
      options = opts,
      pca_fit = pca_fit,
      estimates = estimates
    ),
    opts$fit_rds
  )
  message("Wrote estimates to ", opts$output)
  message("Wrote control-factor loadings to ", opts$loadings_output)
  message("Saved fit object to ", opts$fit_rds)
}

main()
