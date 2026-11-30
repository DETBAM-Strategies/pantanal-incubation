library(mgcv)
library(dplyr)
library(tidyr)
library(cmdstanr)
library(posterior)
library(ggplot2)
library(tidybayes)
library(here)

set.seed(1312)

dilution_levels <- c("1", "0.1", "0.01")
location_levels <- c("A", "B")
sampling_times <- c(48, 96, 144)

T_max <- 144

# Shared measurement bias at time zero
delta_true <- -0.8

# Instrument measurement uncertainty
sigma_0 <- 0.05
sigma_m <- 0.05

# True initial oxygen concentrations by dilution
initial <- tibble(
  dilution = factor(
    dilution_levels,
    levels = dilution_levels
  ),
  O0_true = c(8.8, 9.0, 9.2)
)

group_pars <- expand_grid(
  dilution = factor(
    dilution_levels,
    levels = dilution_levels
  ),
  location = factor(
    location_levels,
    levels = location_levels
  )
) |>
  left_join(initial, by = "dilution") |>
  mutate(
    # Initial proportional consumption coefficient
    k0 = c(
      0.008, 0.006,
      0.004, 0.003,
      0.001, 0.0008
    ),
    
    # Temporal change in log proportional consumption
    beta = c(
      -0.8, -0.4,
      0.5,  0.7,
      1.5,  1.8
    ),
    
    # Baseline among-vessel standard deviation
    sigma_bio = c(
      0.20, 0.25,
      0.25, 0.30,
      0.15, 0.20
    )
  )

dat0 <- initial |>
  mutate(
    oxygen = O0_true +
      delta_true +
      rnorm(n(), 0, sigma_0),
    
    dilutionID = as.integer(dilution)
  ) |>
  select(
    dilution,
    dilutionID,
    oxygen,
    O0_true
  )

oxygen_fun <- function(time, O0, k0, beta,
                       T_max = 144) {
  
  H <- k0 * time
  
  idx <- abs(beta) > 1e-8
  
  H[idx] <- k0[idx] * T_max /
    beta[idx] *
    expm1(beta[idx] * time[idx] / T_max)
  
  O0 * exp(-H)
}

dat0 <- dat0 |>
  mutate(
    dilution = factor(
      dilution, levels = dilution_levels
    ),
    dilutionID = as.integer(dilution)
  )

dat <- expand_grid(
  time = sampling_times,
  dilution = factor(
    dilution_levels,
    levels = dilution_levels
  ),
  location = factor(
    location_levels,
    levels = location_levels
  ),
  replicate = 1:3
) |>
  left_join(
    group_pars,
    by = c("dilution", "location")
  ) |>
  mutate(
    vesselID = row_number(),
    
    # Latent population mean oxygen
    oxygen_true = oxygen_fun(
      time, O0_true, k0, beta, T_max
    ),
    
    # Increasing among-vessel variability
    sigma_vessel = sigma_bio *
      exp(0.5 * time / T_max),
    
    # True individual vessel concentration
    oxygen_vessel = rnorm(
      n(), oxygen_true, sigma_vessel
    ),
    
    # Observed individual vessel concentration
    oxygen = oxygen_vessel +
      rnorm(n(), 0, sigma_m),
    
    # True instantaneous consumption rate
    k_true = k0 * exp(beta * time / T_max),
    
    consumption_true = k_true * oxygen_true,
    
    # Model identifiers
    dilutionID = as.integer(dilution),
    
    group = interaction(
      dilution, location, drop = TRUE
    ),
    
    groupID = as.integer(group),
    
    timeID = match(time, sampling_times)
  )


dat <- dat |>
  filter(time > 0) |>
  mutate(
    dilution = factor(
      dilution, levels = dilution_levels
    ),
    location = factor(location),
    dilutionID = as.integer(dilution),
    group = interaction(
      dilution, location, drop = TRUE
    ),
    groupID = as.integer(group),
    timeID = match(time, sort(unique(time)))
  )

group_key <- dat |>
  distinct(groupID, dilutionID, dilution, location) |>
  arrange(groupID)

time_key <- sort(unique(dat$time))

T_max <- max(dat$time)

basis_dat <- data.frame(
  time_s = sort(unique(c(0, dat$time))) / T_max
)

sm <- smoothCon(
  s(time_s, bs = "cr", k = 4),
  data = basis_dat,
  absorb.cons = TRUE
)[[1]]

eig <- eigen(sm$S[[1]], symmetric = TRUE)

pen <- eig$values > max(eig$values) * 1e-8

U <- eig$vectors[, !pen, drop = FALSE]

Z <- eig$vectors[, pen, drop = FALSE] %*%
  diag(
    1 / sqrt(eig$values[pen]),
    nrow = sum(pen)
  )

basis0 <- PredictMat(
  sm, data.frame(time_s = 0)
)

get_basis <- function(time) {
  
  M <- PredictMat(
    sm,
    data.frame(time_s = time / T_max)
  )
  
  # Anchor the basis at t = 0
  M <- sweep(
    M, 2, as.numeric(basis0), "-"
  )
  
  list(
    X = M %*% U,
    B = M %*% Z
  )
}

obs_basis <- get_basis(dat$time)

X <- obs_basis$X
B <- obs_basis$B

time_pred <- seq(
  0, T_max, length.out = 100
)

pred_basis <- get_basis(time_pred)

Xp <- pred_basis$X
Bp <- pred_basis$B

# Derivative with respect to time in hours
h <- 1e-3

basis_plus <- get_basis(time_pred + h)
basis_minus <- get_basis(time_pred - h)

dXp <- (basis_plus$X - basis_minus$X) / (2 * h)
dBp <- (basis_plus$B - basis_minus$B) / (2 * h)

Xp[1, ]
Bp[1, ]

stopifnot(
  all(abs(Xp[1, ]) < 1e-8),
  all(abs(Bp[1, ]) < 1e-8)
)

time_sample <- c(0, time_key)

sample_basis <- get_basis(time_sample)

stan_data <- list(
  
  # Dimensions
  N = nrow(dat),
  N0 = nrow(dat0),
  G = nrow(group_key),
  D = length(dilution_levels),
  T = length(time_key),
  
  K = ncol(B),
  L = ncol(X),
  
  # Initial observations
  y0 = dat0$oxygen,
  dilution0 = dat0$dilutionID,
  
  # Destructive observations
  y = dat$oxygen,
  group = dat$groupID,
  timeID = dat$timeID,
  
  group_dilution = group_key$dilutionID,
  
  # Observed spline basis
  X = X,
  B = B,
  
  # Prior on initial oxygen
  mu_O0 = 9,
  sd_O0 = 2,
  
  # Prior on measurement bias
  mu_delta = -0.8,
  sd_delta = 0.2,
  
  # Instrument measurement uncertainty
  sigma_0 = 0.05,
  sigma_m = 0.05,
  
  # Continuous predictions
  N_pred = length(time_pred),
  time_pred = time_pred,
  
  Xp = Xp,
  Bp = Bp,
  
  dXp = dXp,
  dBp = dBp,
  
  # Predictions at actual sampling times
  time_sample = time_sample,
  X_sample = sample_basis$X,
  B_sample = sample_basis$B,
  
  prior_only = 0
)

mod <- cmdstan_model(here::here("code/latent-DO-spline.stan"))

fit <- mod$sample(
  data = stan_data,
  chains = 4,
  parallel_chains = 4,
  iter_warmup = 1000,
  iter_sampling = 1000,
  adapt_delta = 0.95,
  seed = 123
)

fit$summary(c(
  "O0",
  "delta_0",
  "sigma_vessel",
  "consumption_total",
  "consumption_mean",
  "consumption_interval"
))

rate_interval <- fit$draws(
  "consumption_interval"
) |>
  spread_draws(
    consumption_interval[t, g]
  ) |>
  group_by(t, g) |>
  mean_qi(
    consumption_interval,
    .width = 0.95
  ) |>
  ungroup() |>
  left_join(
    group_key,
    by = c("g" = "groupID")
  ) |>
  mutate(
    start = time_sample[t],
    end = time_sample[t + 1],
    midpoint = (start + end) / 2
  )

ggplot(
  rate_interval,
  aes(
    midpoint,
    consumption_interval,
    colour = dilution
  )
) +
  geom_pointrange(
    aes(ymin = .lower, ymax = .upper),
    position = position_dodge(width = 6)
  ) +
  geom_hline(
    yintercept = 0,
    linetype = 2
  ) +
  facet_wrap(~location) +
  scale_x_continuous(
    breaks = c(24, 72, 120),
    labels = c("0–48", "48–96", "96–144")
  ) +
  labs(
    x = "Incubation interval (hours)",
    y = expression(
      Oxygen~consumption~(mg~L^{-1}~h^{-1})
    )
  ) +
  theme_bw()

time_grid <- sort(unique(c(
  seq(0, T_max, by = 1),
  dat$time,
  time_sample
)))

grid_basis <- get_basis(time_grid)

obs_gridID <- match(dat$time, time_grid)

sample_gridID <- match(
  time_sample, time_grid
)


stan_data$Q <- length(time_grid)
stan_data$time_grid <- time_grid

stan_data$X_grid <- grid_basis$X
stan_data$B_grid <- grid_basis$B

stan_data$obs_gridID <- obs_gridID
stan_data$sample_gridID <- sample_gridID

# Prior on initial proportional depletion
stan_data$mu_log_k <- log(0.005)
stan_data$sd_log_k <- 1

remove_vars <- c(
  "X", "B",
  "Xp", "Bp", "dXp", "dBp",
  "N_pred", "time_pred",
  "X_sample", "B_sample"
)

stan_data[remove_vars] <- NULL


mod <- cmdstan_model(here::here("code/latent-DO-monotonic-spline.stan"))

fit <- fit$model(
  data = stan_data,
  chains = 4,
  parallel_chains = 4,
  warmup = 1000,
  samples = 1000,
  delta = 0.95,
  seed = 1312
)

fit$summary(c(
  "O0",
  "delta_0",
  "sigma_vessel",
  "consumption_total",
  "consumption_mean",
  "consumption_interval"
))

rate_interval <- fit$draws(
  "consumption_interval"
) |>
  spread_draws(
    consumption_interval[t, g]
  ) |>
  group_by(t, g) |>
  mean_qi(
    consumption_interval,
    .width = 0.95
  ) |>
  ungroup() |>
  left_join(
    group_key,
    by = c("g" = "groupID")
  ) |>
  mutate(
    start = time_sample[t],
    end = time_sample[t + 1],
    midpoint = (start + end) / 2
  )

ggplot(
  rate_interval,
  aes(
    midpoint,
    consumption_interval,
    colour = dilution
  )
) +
  geom_pointrange(
    aes(ymin = .lower, ymax = .upper),
    position = position_dodge(width = 6)
  ) +
  geom_hline(
    yintercept = 0,
    linetype = 2
  ) +
  facet_wrap(~location) +
  scale_x_continuous(
    breaks = c(24, 72, 120),
    labels = c("0–48", "48–96", "96–144")
  ) +
  labs(
    x = "Incubation interval (hours)",
    y = expression(
      Oxygen~consumption~(mg~L^{-1}~h^{-1})
    )
  ) +
  theme_bw()
