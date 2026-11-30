
data {
  // Data dimensions
  int<lower=1> N;
  int<lower=1> N0;
  int<lower=1> G;
  int<lower=1> D;
  int<lower=1> T;

  int<lower=1> K;
  int<lower=1> L;

  // Initial oxygen observations
  vector[N0] y0;
  array[N0] int<lower=1, upper=D> dilution0;

  // Destructive oxygen observations
  vector[N] y;
  array[N] int<lower=1, upper=G> group;
  array[N] int<lower=1, upper=T> timeID;

  // Map treatments to dilution levels
  array[G] int<lower=1, upper=D> group_dilution;

  // Integration grid
  int<lower=2> Q;
  vector[Q] time_grid;

  matrix[Q, L] X_grid;
  matrix[Q, K] B_grid;

  array[N] int<lower=1, upper=Q> obs_gridID;

  // Actual sampling times, including zero
  vector[T + 1] time_sample;
  array[T + 1] int<lower=1, upper=Q> sample_gridID;

  // Prior on initial oxygen concentration
  real<lower=0> mu_O0;
  real<lower=0> sd_O0;

  // Prior on shared measurement bias
  real mu_delta;
  real<lower=0> sd_delta;

  // Prior on initial proportional consumption
  real mu_log_k;
  real<lower=0> sd_log_k;

  // Instrument measurement uncertainty
  real<lower=0> sigma_0;
  real<lower=0> sigma_m;

  // Prior predictive switch
  int<lower=0, upper=1> prior_only;
}

parameters {
  // Initial oxygen by dilution
  vector<lower=0>[D] O0;

  // Shared time-zero measurement bias
  real z_delta;

  // Initial log proportional consumption
  real alpha_k;
  real<lower=0> sigma_alpha_k;
  vector[G] z_alpha_k;

  // Global linear temporal component
  vector[L] beta_global;

  // Treatment-specific linear deviations
  real<lower=0> sigma_beta;
  matrix[L, G] z_beta;

  // Global nonlinear temporal component
  real<lower=0> sigma_smooth;
  vector[K] z_smooth;

  // Treatment-specific nonlinear deviations
  real<lower=0> sigma_group;
  matrix[K, G] z_group;

  // Global log among-vessel SD
  real eta_sigma;

  // Treatment-specific variability
  real<lower=0> tau_sigma_group;
  vector[G] z_sigma_group;

  // Time-specific variability
  real<lower=0> tau_sigma_time;
  vector[T] z_sigma_time;
}

transformed parameters {
  real delta_0;

  vector[G] alpha_k_group;
  matrix[L, G] beta_group;
  matrix[K, G] b_group;

  matrix<lower=0>[T, G] sigma_vessel;
  matrix<lower=0>[T, G] sigma_total;

  // Proportional consumption coefficient (1/h)
  matrix<lower=0>[Q, G] k_rate;

  // Latent mean oxygen concentration
  matrix<lower=0>[Q, G] oxygen_grid;

  vector[N0] mu0_obs;
  vector[N] oxygen_true;

  // Shared measurement bias
  delta_0 = mu_delta + sd_delta * z_delta;

  alpha_k_group =
    alpha_k + sigma_alpha_k * z_alpha_k;

  for (g in 1:G) {

    real H = 0;

    beta_group[, g] =
      beta_global + sigma_beta * z_beta[, g];

    b_group[, g] =
      sigma_smooth * z_smooth +
      sigma_group * z_group[, g];

    // Positive proportional consumption
    k_rate[, g] = exp(
      rep_vector(alpha_k_group[g], Q) +
      X_grid * beta_group[, g] +
      B_grid * b_group[, g]
    );

    // Shared latent initial oxygen
    oxygen_grid[1, g] =
      O0[group_dilution[g]];

    // Integrate cumulative proportional depletion
    for (q in 2:Q) {

      H += 0.5 *
        (k_rate[q - 1, g] + k_rate[q, g]) *
        (time_grid[q] - time_grid[q - 1]);

      oxygen_grid[q, g] =
        O0[group_dilution[g]] * exp(-H);
    }

    // Among-vessel variability
    for (t in 1:T) {

      sigma_vessel[t, g] = exp(
        eta_sigma +
        tau_sigma_group * z_sigma_group[g] +
        tau_sigma_time * z_sigma_time[t]
      );

      sigma_total[t, g] = sqrt(
        square(sigma_vessel[t, g]) +
        square(sigma_m)
      );
    }
  }

  // Initial observation model
  for (i in 1:N0) {
    mu0_obs[i] =
      O0[dilution0[i]] + delta_0;
  }

  // Expected destructive sample concentrations
  for (i in 1:N) {
    oxygen_true[i] =
      oxygen_grid[obs_gridID[i], group[i]];
  }
}

model {
  // Initial oxygen concentration
  O0 ~ normal(mu_O0, sd_O0);

  // Shared measurement bias
  z_delta ~ std_normal();

  // Initial proportional consumption
  alpha_k ~ normal(mu_log_k, sd_log_k);
  sigma_alpha_k ~ normal(0, 0.75);
  z_alpha_k ~ std_normal();

  // Linear temporal components
  beta_global ~ normal(0, 1);
  sigma_beta ~ normal(0, 0.5);
  to_vector(z_beta) ~ std_normal();

  // Nonlinear temporal components
  sigma_smooth ~ normal(0, 0.5);
  z_smooth ~ std_normal();

  sigma_group ~ normal(0, 0.25);
  to_vector(z_group) ~ std_normal();

  // Among-vessel variability
  eta_sigma ~ normal(log(0.2), 1);

  tau_sigma_group ~ normal(0, 0.5);
  z_sigma_group ~ std_normal();

  tau_sigma_time ~ normal(0, 0.5);
  z_sigma_time ~ std_normal();

  if (prior_only == 0) {

    // Initial measurements
    y0 ~ normal(mu0_obs, sigma_0);

    // Destructive measurements
    for (i in 1:N) {

      y[i] ~ normal(
        oxygen_true[i],
        sigma_total[timeID[i], group[i]]
      );
    }
  }
}

generated quantities {
  // Absolute instantaneous consumption
  matrix[Q, G] consumption_rate;

  // Cumulative consumption
  matrix[Q, G] consumption_cumulative;

  // Oxygen at actual sampling times
  matrix[T + 1, G] oxygen_sample;

  // Interval-average consumption
  matrix[T, G] consumption_interval;

  // Whole-experiment consumption
  vector[G] consumption_total;
  vector[G] consumption_mean;

  // Posterior predictive observations
  vector[N0] y0_rep;
  vector[N] y_rep;

  // Bias-corrected initial measurements
  vector[N0] oxygen0_corrected;

  // Conditional pointwise log-likelihood
  vector[N0 + N] log_lik;

  for (g in 1:G) {

    // Absolute oxygen consumption (mg/L/h)
    consumption_rate[, g] =
      k_rate[, g] .* oxygen_grid[, g];

    // Cumulative consumption (mg/L)
    consumption_cumulative[, g] =
      rep_vector(O0[group_dilution[g]], Q) -
      oxygen_grid[, g];

    // Extract actual sampling times
    for (t in 1:(T + 1)) {
      oxygen_sample[t, g] =
        oxygen_grid[sample_gridID[t], g];
    }

    // Mean consumption within intervals
    for (t in 1:T) {

      consumption_interval[t, g] =
        (oxygen_sample[t, g] -
         oxygen_sample[t + 1, g]) /
        (time_sample[t + 1] -
         time_sample[t]);
    }

    // Whole-experiment consumption
    consumption_total[g] =
      O0[group_dilution[g]] -
      oxygen_sample[T + 1, g];

    consumption_mean[g] =
      consumption_total[g] /
      (time_sample[T + 1] - time_sample[1]);
  }

  for (i in 1:N0) {

    y0_rep[i] =
      normal_rng(mu0_obs[i], sigma_0);

    oxygen0_corrected[i] =
      y0[i] - delta_0;

    log_lik[i] =
      normal_lpdf(y0[i] | mu0_obs[i], sigma_0);
  }

  for (i in 1:N) {

    y_rep[i] = normal_rng(
      oxygen_true[i],
      sigma_total[timeID[i], group[i]]
    );

    log_lik[N0 + i] = normal_lpdf(
      y[i] |
      oxygen_true[i],
      sigma_total[timeID[i], group[i]]
    );
  }
}
