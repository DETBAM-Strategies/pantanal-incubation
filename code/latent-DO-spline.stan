
data {
  // Data dimensions
  int<lower=1> N;   // Destructive observations
  int<lower=1> N0;  // Independent initial observations
  int<lower=1> G;   // Treatment combinations
  int<lower=1> D;   // Dilution levels
  int<lower=1> T;   // Destructive sampling times

  int<lower=1> K;   // Penalized basis dimension
  int<lower=1> L;   // Unpenalized basis dimension

  // Initial oxygen observations
  vector[N0] y0;
  array[N0] int<lower=1, upper=D> dilution0;

  // Destructive oxygen observations
  vector[N] y;
  array[N] int<lower=1, upper=G> group;
  array[N] int<lower=1, upper=T> timeID;

  // Map treatment combinations to dilution levels
  array[G] int<lower=1, upper=D> group_dilution;

  // Anchored spline basis matrices
  matrix[N, L] X;
  matrix[N, K] B;

  // Prior information on initial oxygen concentration
  real<lower=0> mu_O0;
  real<lower=0> sd_O0;

  // Informative prior on shared initial bias
  real mu_delta;
  real<lower=0> sd_delta;

  // Independently estimated measurement uncertainty
  real<lower=0> sigma_0;
  real<lower=0> sigma_m;

  // Prediction dimensions
  int<lower=2> N_pred;
  vector[N_pred] time_pred;

  matrix[N_pred, L] Xp;
  matrix[N_pred, K] Bp;

  matrix[N_pred, L] dXp;
  matrix[N_pred, K] dBp;

  // Basis evaluated at actual sampling times,
  // including time zero
  vector[T + 1] time_sample;
  matrix[T + 1, L] X_sample;
  matrix[T + 1, K] B_sample;

  // Prior predictive switch
  int<lower=0, upper=1> prior_only;
}

parameters {
  // Latent initial oxygen by dilution
  vector<lower=0>[D] O0;

  // Shared initial measurement bias
  real z_delta;

  // Global linear component
  vector[L] beta_global;

  // Treatment-level linear deviations
  real<lower=0> sigma_beta;
  matrix[L, G] z_beta;

  // Global nonlinear component
  real<lower=0> sigma_smooth;
  vector[K] z_smooth;

  // Treatment-level nonlinear deviations
  real<lower=0> sigma_group;
  matrix[K, G] z_group;

  // Global log among-vessel SD
  real eta_sigma;

  // Treatment-specific SD deviations
  real<lower=0> tau_sigma_group;
  vector[G] z_sigma_group;

  // Time-specific SD deviations
  real<lower=0> tau_sigma_time;
  vector[T] z_sigma_time;
}

transformed parameters {
  real delta_0;

  matrix[L, G] beta_group;
  matrix[K, G] b_group;

  // Biological among-vessel standard deviations
  matrix<lower=0>[T, G] sigma_vessel;

  // Total observation standard deviations
  matrix<lower=0>[T, G] sigma_total;

  // Expected oxygen concentrations
  vector[N0] mu0_obs;
  vector[N] oxygen_true;

  delta_0 = mu_delta + sd_delta * z_delta;

  for (g in 1:G) {

    beta_group[, g] =
      beta_global +
      sigma_beta * z_beta[, g];

    b_group[, g] =
      sigma_smooth * z_smooth +
      sigma_group * z_group[, g];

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

  // Initial observation process
  for (i in 1:N0) {
    mu0_obs[i] =
      O0[dilution0[i]] + delta_0;
  }

  // Destructive sampling process
  for (i in 1:N) {

    oxygen_true[i] =
      O0[group_dilution[group[i]]] *
      exp(
        X[i] * beta_group[, group[i]] +
        B[i] * b_group[, group[i]]
      );
  }
}

model {
  // Initial oxygen concentrations
  O0 ~ normal(mu_O0, sd_O0);

  // Shared measurement bias
  z_delta ~ std_normal();

  // Linear components on log scale
  beta_global ~ normal(0, 1);
  sigma_beta ~ normal(0, 0.5);
  to_vector(z_beta) ~ std_normal();

  // Nonlinear components on log scale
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

    // Independent destructive measurements
    for (i in 1:N) {
      y[i] ~ normal(
        oxygen_true[i],
        sigma_total[timeID[i], group[i]]
      );
    }
  }
}

generated quantities {
  // Continuous oxygen trajectories
  matrix[N_pred, G] oxygen_pred;
  matrix[N_pred, G] consumption_rate;

  // Oxygen concentrations at actual sampling times
  matrix[T + 1, G] oxygen_sample;

  // Mean consumption over each sampling interval
  matrix[T, G] consumption_interval;

  // Cumulative consumption since time zero
  matrix[N_pred, G] consumption_cumulative;

  // Whole-experiment consumption
  vector[G] consumption_total;
  vector[G] consumption_mean;

  // Posterior predictive observations
  vector[N0] y0_rep;
  vector[N] y_rep;

  // Individual latent vessel oxygen concentrations
  vector[N] oxygen_vessel;

  // Bias-corrected initial observations
  vector[N0] oxygen0_corrected;

  // Conditional pointwise log-likelihood
  vector[N0 + N] log_lik;

  for (g in 1:G) {

  // Latent mean oxygen concentration
  oxygen_pred[, g] =
    O0[group_dilution[g]] *
    exp(
      Xp * beta_group[, g] +
      Bp * b_group[, g]
    );

  // Instantaneous oxygen consumption
  // Chain rule for log-link GAM
  consumption_rate[, g] =
    -oxygen_pred[, g] .*
    (dXp * beta_group[, g] +
     dBp * b_group[, g]);

  // Cumulative oxygen consumption
  consumption_cumulative[, g] =
    rep_vector(O0[group_dilution[g]], N_pred) -
    oxygen_pred[, g];

  // Oxygen at actual sampling times
  oxygen_sample[, g] =
    O0[group_dilution[g]] *
    exp(
      X_sample * beta_group[, g] +
      B_sample * b_group[, g]
    );

  // Interval-specific consumption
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
    oxygen_pred[N_pred, g];

  consumption_mean[g] =
    consumption_total[g] /
    time_pred[N_pred];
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

    real v_bio = square(
      sigma_vessel[timeID[i], group[i]]
    );

    real v_obs = square(sigma_m);

    real weight = v_bio / (v_bio + v_obs);

    // Posterior predictive observation
    y_rep[i] = normal_rng(
      oxygen_true[i],
      sigma_total[timeID[i], group[i]]
    );

    // Conditional posterior of individual
    // latent vessel oxygen concentration
    if (sigma_m > 0) {
      oxygen_vessel[i] = normal_rng(
        oxygen_true[i] +
          weight * (y[i] - oxygen_true[i]),
        sqrt(v_bio * v_obs / (v_bio + v_obs))
      );
    } else {
      oxygen_vessel[i] = y[i];
    }

    log_lik[N0 + i] = normal_lpdf(
      y[i] |
      oxygen_true[i],
      sigma_total[timeID[i], group[i]]
    );
  }
}
