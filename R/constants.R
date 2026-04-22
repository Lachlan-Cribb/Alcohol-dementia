#### Simulation params ####
sim_time_points <- 9
sim_time_fixed_covs <- c("W1", "W2", "W3")
sim_time_varying_covs <- c("L1", "L2", "L3", "L4", "L5", "L6")
sim_cov_histories <- list(
  covs = c(sim_time_varying_covs, "A"),
  lags = c(3, 3, 3, 3, 3, 3, sim_time_points - 1)
)

#### real data params ####
## bootstrapping
n_boot_samples <- 250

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
  "Pt_Cr",
  "BL_LDL_mmolL",
  "BL_SES",
  "BL_Parent_Dementia"
)

time_varying_covariates <- c(
  "Cancer",
  "CVD_protocol",
  "Diabetes",
  "Live_Alone",
  "SmkStatus",
  "NMeds",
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

## Covariate histories: lag/cumulative summaries, with lags_only covariates shifted to prior visit

time_points <- 9

cov_histories <- list(
  covs = c(time_varying_covariates, "A"),
  lags = c(1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, time_points - 1),
  lags_only = c(
    "NMeds",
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
  ),
  cumsum = c("Cancer", "CVD_protocol", "Diabetes", "Live_Alone", "SmkStatus"),
  cumavg = c(
    "NMeds",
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
)

## Covariate histories for sensitivity analysis

cov_histories_sens1 <- list(
  covs = c(time_varying_covariates, "A"),
  lags = c(3, 3, 3, 3, 3, 3, 3, 3, 3, 3, 3, 3, 3, 3, 3, 3, 3, 3, time_points - 1),
  lags_only = c(
    "NMeds",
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
  ),
  cumsum = c("Cancer", "CVD_protocol", "Diabetes", "Live_Alone", "SmkStatus"),
  cumavg = c(
    "NMeds",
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
)
