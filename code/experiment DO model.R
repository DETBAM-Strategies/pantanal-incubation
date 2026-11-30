library(stanli)
library(mgcv)
library(readr)
library(dplyr)
library(ggplot2)
library(here)
library(cmdstanr)
here::i_am('code/experiment DO model.R')
library(tidybayes)
theme_set(theme_minimal())

## determine the uncertainty in initial DO measurements
## based on ratio of winkler and YSI measurements

#set thiosulfate concentration
thiosulfate_N <- 0.00891

#calculate concentrations, streamline for combining with intro
#read in winkler data from experiments
data_o2 <- read_csv("data/Pantanal_Experiment_Winkler.csv") %>% 
  rename_with(tolower) %>% 
  #make dilution treatment categorical
  dplyr::mutate(dilution = as.factor(dilution))%>%
  #calculate oxygen concentrations
  dplyr::mutate(oxygen_mgl = thiosulfate_ml*thiosulfate_N*8000/volume_ml)%>%
  # Calculate the average
  dplyr::mutate(method = "titration")%>%
  dplyr::select(time_h, dilution, location, oxygen_mgl, method) %>% 
  bind_rows(data.frame(time_h = rep(144,3),
            dilution = rep(as.factor("1"),3),
            location = rep('Deep',3),
            oxygen_mgl = rep(0.00,3),
            method = rep('estimate',3))) %>% 
  dplyr::mutate(dilutionID = as.integer(as.factor(dilution)),
                groupID = as.integer(interaction(dilution, location, drop = FALSE)),
                timeID = match(time_h, sort(unique(time_h)))) %>% 
  dplyr::filter(!is.na(oxygen_mgl))

## data o2 summary
data_o2_summary = data_o2 %>% 
  dplyr::summarise(mean = mean(oxygen_mgl, na.rm = TRUE),
                   sd = sd(oxygen_mgl, na.rm = TRUE), .by = c('dilution','location','time_h'))

## Initial DO
data_o2_initial <- read_csv("data/Pantanal_Experiment_InitialDO.csv") %>% 
  rename_with(tolower) %>% 
  #set time as zero
  dplyr::mutate(time_h = 0) %>% 
  #make dilution treatment categorical
  dplyr::mutate(dilution = as.factor(dilution)) %>% 
  dplyr::select(time_h, dilution, location, sonde = "sonde-do_mgl", 
                saturation = "do_saturation_calculated", ratio_corrected = "meio-corrected") %>% 
  dplyr::mutate(delta = saturation - ratio_corrected) %>% 
  dplyr::summarise(time_h = unique(time_h),
                   sonde = mean(sonde),
                   saturation = mean(saturation),
                   oxygen_mgl = mean(ratio_corrected),
                   delta = mean(delta), .by = 'dilution') %>% 
  dplyr::mutate(dilutionID = as.integer(as.factor(dilution)))

group_key <- data_o2 |>
  distinct(groupID, dilutionID, dilution, location) |>
  arrange(groupID)

time_key <- sort(unique(data_o2$time_h))

time_max = 144

# construct smooth basis for prediction

basis_dat <- data.frame(
  time_s = sort(unique(c(0, data_o2$time_h)))/time_max
)

sm = smoothCon(
  s(time_s, bs = 'cr', k = 4),
  data = basis_dat,
  absorb.cons = TRUE
)[[1]]

eig <- eigen(sm$S[[1]], symmetric = TRUE)

pen <- eig$values > max(eig$values) * 1e-8

U <- eig$vectors[, !pen, drop = FALSE]

Z <- eig$vectors[, pen, drop = FALSE] %*%
  diag(
    1 / sqrt(eig$values[pen]), nrow = sum(pen)
  )

basis0 <- PredictMat(
  sm, data.frame(time_s = 0)
)

get_basis <- function(time){
  M <- PredictMat(
    sm, data.frame(time_s = time/time_max)
  )
  
  # Anchor the basis at time= 0
  M <- sweep(
    M, 2, as.numeric(basis0), "-"
  )
  
  list(
    X = M %*% U,
    B = M %*% Z
  )
}

obs_basis = get_basis(data_o2$time_h)

X = obs_basis$X
B = obs_basis$B

time_pred <- seq(
  0, time_max, length.out = 100
)

pred_basis <- get_basis(time_pred)

Xp <- pred_basis$X
Bp <- pred_basis$B

# Derivative with respect to time in hours
h <- 1e-3

basis_plus = get_basis(time_pred + h)
basis_minus = get_basis(time_pred - h)

dXp <- (basis_plus$X - basis_minus$X) / (2*h)
dBp <- (basis_plus$B - basis_minus$B) / (2*h)

time_sample <- c(0, time_key)

sample_basis <- get_basis(time_sample)

time_grid <- sort(unique(c(
  seq(0, time_max, by = 1),
  data_o2$time_h,
  time_sample
)))

grid_basis <- get_basis(time_grid)

obs_gridID <- match(data_o2$time_h, time_grid)

sample_gridID <- match(
  time_sample, time_grid
)

# set stan_data
stan_data <- list(
  N = nrow(data_o2),
  N0 = nrow(data_o2_initial),
  G = nrow(group_key),
  D = length(unique(levels(data_o2$dilution))),
  T = length(time_key),
  
  K = ncol(B),
  L = ncol(X),
  
  # Initial observations
  y0 = data_o2_initial$oxygen_mgl,
  dilution0 = data_o2_initial$dilutionID,
  
  # Destructive observations
  y = data_o2$oxygen_mgl,
  group = data_o2$groupID,
  timeID = data_o2$timeID,
  
  group_dilution = group_key$dilutionID,
  
  # Prior on initial oxygen
  mu_O0 = mean(data_o2_initial$saturation),
  sd_O0 = sd(data_o2_initial$saturation),
  
  # Prior on measurement bias
  mu_delta = mean(data_o2_initial$delta),
  sd_delta = sd(data_o2_initial$delta),
  
  # Instrument measurement uncertainty
  sigma_0 = 0.05,
  sigma_m = 0.0,
  
  # continuous predictions
  Q = length(time_grid),
  time_grid = time_grid,
  time_sample = time_sample,
  
  X_grid = grid_basis$X,
  B_grid = grid_basis$B,
  obs_gridID = obs_gridID,
  sample_gridID = sample_gridID,
  
  # Prior on initial proportional depletion
  mu_log_k = log(0.005),
  sd_log_k = 1,
  
  prior_only = 0
  )

# compile model
mod = cmdstan_model(here::here("code/latent-DO-monotonic-spline.stan"))

# prior only for prior predictive checks
stan_data$prior_only <- 1

fit_prior <- mod$sample(
  data = stan_data,
  chains = 4,
  parallel_chains = 4,
  iter_warmup = 1000,
  iter_sampling = 1000,
  seed = 1312
)
fit_prior$save_object(here::here('data/models/Pantanal-incubation-prior.rds'))
# view the summary of the prior fit
y = fit_prior$summary()

# Sample the full model
stan_data$prior_only <- 0

fit <- mod$sample(
  data = stan_data,
  chains = 4,
  parallel_chains = 4,
  iter_warmup = 1000,
  iter_sampling = 1000,
  seed = 1312,
  adapt_delta = 0.95,
  max_treedepth = 12,
  refresh = 250
)
fit$save_object(here::here('data/models/Pantanal-incubation-fit.rds'))
fit = readRDS(here::here('data/models/Pantanal-incubation-fit.rds'))
# visualize the daily decay estimates
vars = 'k_rate'

k_day = fit$summary(variables = vars)

k_day_df = k_day %>% 
  dplyr::select(variable, mean, sd) %>% 
  dplyr::mutate(time_h = stringr::str_extract(variable, "k_rate\\[(\\d{1,3}),\\d{1}\\]", group = 1),
                groupID = as.integer(stringr::str_extract(variable, "k_rate\\[\\d{1,3},(\\d{1})\\]", group = 1))) %>% 
  left_join(group_key)


k_day_df %>% 
  dplyr::mutate(time_h = as.numeric(time_h),
                groupID = as.character(groupID),
                mean = mean*-1) %>%
  dplyr::mutate(mean = case_when(time_h >= 96 & dilution == 1 ~ NA_real_,
                                 .default = mean),
                sd = case_when(time_h >= 96 & dilution == 1 ~ NA_real_,
                               .default = sd)) %>% 
  ggplot()+
  geom_ribbon(aes(x = time_h, ymin = mean-sd, ymax = mean+sd, group = dilution, fill = dilution), alpha = 0.5)+
  geom_line(aes(x = time_h, y = mean, group = dilution, color = dilution)) + 
  coord_cartesian(ylim = c(-0.2,0), expand = c(0,0)) + 
  labs(y = expression(italic("k")~"("*h^-1~")"),
       x = 'Time (hours)') + 
  facet_wrap(~location)

o2_day_df = fit$summary(variables = 'oxygen_grid') %>% 
  dplyr::select(variable, mean, sd) %>% 
  dplyr::mutate(time_h = stringr::str_extract(variable, "oxygen_grid\\[(\\d{1,3}),\\d{1}\\]", group = 1),
                groupID = as.integer(stringr::str_extract(variable, "oxygen_grid\\[\\d{1,3},(\\d{1})\\]", group = 1))) %>% 
  left_join(group_key)

o2_day_df %>% 
  dplyr::mutate(time_h = as.numeric(time_h),
                groupID = as.character(groupID)) %>%
  # dplyr::mutate(mean = case_when(time_h >= 96 & dilution == 1 ~ NA_real_,
  #                                .default = mean),
  #               sd = case_when(time_h >= 96 & dilution == 1 ~ NA_real_,
  #                              .default = sd)) %>% 
  ggplot()+
  geom_ribbon(aes(x = time_h, ymin = mean-sd, ymax = mean+sd, group = dilution, fill = dilution), alpha = 0.5)+
  geom_line(aes(x = time_h, y = mean, group = dilution, color = dilution)) + 
  geom_pointrange(data = data_o2_summary, aes(x = time_h, y = mean, ymin = mean - sd, ymax = mean +sd, group = dilution, fill = dilution), shape = 21) + 
  facet_wrap(~location) + 
  labs(x = 'Time (hours)',
       y = expression(O[2]~(mg~L^-1)))
