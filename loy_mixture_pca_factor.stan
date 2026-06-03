data {
  int<lower=1> N;
  int<lower=1> J;
  int<lower=1> K;
  int<lower=1> L;
  matrix[N, J] Y;
  matrix[N, K] X;
  matrix[N, L] F;
  vector[J] y_mean;
  vector[N] age_std;
  real<lower=0> ref_lambda_rate;
  real<lower=0> loy_lambda_rate;
  real mix_prior_logit;
  real<lower=0> mix_intercept_prior_sd;
  real<lower=0> mix_age_slope_prior_sd;
  real<lower=1> nu_y;
  real<lower=0> beta_prior_sd;
  real<lower=0> factor_beta_prior_sd;
  real<lower=0> intercept_prior_sd;
  real<lower=0> sensitivity_prior_sd;
}

parameters {
  matrix[K, J] beta;
  matrix[L, J] factor_beta;
  vector<lower=0>[J] sigma;
  vector<lower=0>[J] sensitivity;
  vector<lower=0>[N] lambda;
  real mix_intercept;
  real<lower=0> mix_age_slope;
}

model {
  vector[N] mu;

  mix_intercept ~ normal(mix_prior_logit, mix_intercept_prior_sd);
  mix_age_slope ~ normal(0, mix_age_slope_prior_sd);

  for (i in 1:N) {
    real eta = mix_intercept + mix_age_slope * age_std[i];
    target += log_mix(
      inv_logit(eta),
      exponential_lpdf(lambda[i] | loy_lambda_rate),
      exponential_lpdf(lambda[i] | ref_lambda_rate)
    );
  }

  for (j in 1:J) {
    beta[1, j] ~ normal(y_mean[j], intercept_prior_sd);
    if (K > 1) {
      beta[2:K, j] ~ normal(0, beta_prior_sd);
    }
    factor_beta[, j] ~ normal(0, factor_beta_prior_sd);
    sigma[j] ~ normal(0, 0.5);
    sensitivity[j] ~ lognormal(0, sensitivity_prior_sd);

    mu = X * beta[, j] + F * factor_beta[, j] - sensitivity[j] * lambda;
    Y[, j] ~ student_t(nu_y, mu, sigma[j]);
  }
}

generated quantities {
  vector[N] loy_fraction;
  vector[N] mixture_prob_loy_prior;
  vector[N] posterior_component_loy;

  for (i in 1:N) {
    real eta = mix_intercept + mix_age_slope * age_std[i];
    real log_loy_component = log_inv_logit(eta)
      + exponential_lpdf(lambda[i] | loy_lambda_rate);
    real log_ref_component = log1m_inv_logit(eta)
      + exponential_lpdf(lambda[i] | ref_lambda_rate);

    loy_fraction[i] = 1 - exp(-log(2) * lambda[i]);
    mixture_prob_loy_prior[i] = inv_logit(eta);
    posterior_component_loy[i] = exp(
      log_loy_component - log_sum_exp(log_loy_component, log_ref_component)
    );
  }
}
