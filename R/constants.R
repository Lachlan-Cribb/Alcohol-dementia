#### Simulation params ####
sim_time_points <- 7
sim_time_fixed_covs <- c("W1", "W2", "W3")
sim_time_varying_covs <- c("L1", "L2", "L3", "L4", "L5", "L6")
sim_cov_histories <- list(
  covs = c(sim_time_varying_covs, "A"),
  lags = c(3, 3, 3, 3, 3, 3, sim_time_points - 1)
)

#### real data params ####
end_of_follow_up <- 8L
outcome_follow_up <- end_of_follow_up + 1L
post_hoc_final_interv <- 4
mnar_delta <- 0.10
mnar_cognitive_tests <- c("MMSE", "SDMT", "COWAT", "HVLT4")

## variables
exposures <- c(
  "Alc_21"
)

time_fixed_covariates <- c(
  "AgeAtRand",
  "Gender",
  "Edu",
  "BL_SmHisFormer",
  "BL_Alc_Total",
  "BL_LDL_mmolL",
  "BL_SES",
  "BL_Parent_Dementia"
)

binary_time_varying_covariates <- c(
  "Cancer",
  "CVD_protocol",
  "Diabetes",
  "Live_Alone",
  "SmkStatus"
)

time_varying_covariates <- c(
  binary_time_varying_covariates,
  "SBP_Mean",
  "BMI",
  "eGFR_CKD",
  "MMSE",
  "COWAT",
  "HVLT4",
  "SDMT",
  "CesdOverall",
  "Frailty_DAI50",
  "life_score",
  "MCS",
  "PCS"
)

cumavg_vars <- c(
  "SBP_Mean",
  "BMI",
  "eGFR_CKD",
  "MMSE",
  "COWAT",
  "HVLT4",
  "SDMT",
  "CesdOverall",
  "Frailty_DAI50",
  "life_score",
  "MCS",
  "PCS"
)

## Covariate histories: lag/cumulative summaries

time_points <- length(c(1, 3:end_of_follow_up))

cov_histories <- list(
  covs = c(time_varying_covariates, "A"),
  lags = c(rep(1, length(time_varying_covariates)), time_points - 1),
  cumavg = cumavg_vars
)

## Covariate histories for sensitivity analysis - lags_only covariates shifted to prior visit

cov_histories_sens1 <- list(
  covs = c(time_varying_covariates, "A"),
  lags = c(rep(1, length(time_varying_covariates)), time_points - 1),
  lags_only = cumavg_vars,
  cumavg = cumavg_vars
)

## Covariate histories with only 1 lag

cov_histories_sens2 <- list(
  covs = c(time_varying_covariates, "A"),
  lags = c(rep(1, length(time_varying_covariates)), time_points - 1)
)

## Covariate histories for negative treatment control

cov_histories_ntc <- list(
  covs = c(time_varying_covariates, "A"),
  lags = c(rep(1, length(time_varying_covariates)), 0),
  lags_only = time_varying_covariates,
  cumavg = cumavg_vars
)

## Covariate histories for post-hoc truncated intervention

cov_histories_short <- list(
  covs = c(time_varying_covariates, "A"),
  lags = c(rep(1, length(time_varying_covariates)), post_hoc_final_interv - 2),
  cumavg = cumavg_vars
)
post_hoc_final_interv
