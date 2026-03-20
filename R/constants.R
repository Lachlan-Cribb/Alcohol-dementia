#### Simulation params ####
sim_time_points <- 9
sim_baseline_covs <- c("W1", "W2", "W3")
sim_time_varying_covs <- c("L1", "L2", "L3", "L4", "L5", "L6")
sim_num_lags <- c(
  sim_time_points - 1,
  sim_time_points - 1,
  0,
  0,
  sim_time_points - 1,
  sim_time_points - 1
)

#### real data params ####
## bootstrapping
n_boot_samples <- 250

## variables
exposures <- c(
  "Alc_21"
)

baseline_covariates <- c(
  "AgeAtRand",
  "Gender",
  "Edu",
  "BL_SmHisCurrent",
  "BL_SmHisFormer",
  "BL_Alc_Total",
  "Pt_Cr",
  "BL_Diabetes",
  "BL_LDL_mmolL",
  "BL_COWAT",
  "BL_MMSE",
  "BL_HVLT4",
  "BL_SDMT",
  "BL_CesdOverall",
  "BL_SES",
  "BL_Frailty_DAI50",
  "BL_Parent_Dementia"
)

time_varying_covariates <- c(
  "Cancer",
  "CVD_protocol",
  "Diabetes",
  "NMeds",
  "Live_Alone",
  "SmkStatus",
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

## Number of lags for each time-varying covariate
cov_lags <- c(1, 1, 1, 8, 1, 1, 8, 8, 8, 8, 8, 8, 8, 8, 8, 8, 8, 8, 8)
