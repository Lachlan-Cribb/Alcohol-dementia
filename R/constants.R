sim_baseline_covs <- c("W1", "W2", "W3")
sim_time_varying_covs <- c("L1", "L2", "L3", "L4", "L5", "L6")
sim_num_lags <- c(8, 8, 0, 0, 8, 8) # No lags for L3/L4 (absorbing binary covariates)
exposures <- c(
  "Alc_21",
  "Alc_14"
)

baseline_covariates <- c(
  "AgeAtRand",
  "Gender",
  "Edu",
  "BL_SmHisCurrent",
  "BL_SmHisFormer",
  "BL_Alc_Total",
  "Pt_Cr",
  "DAB",
  "BL_SBP_Mean",
  "BL_BMI",
  "BL_COWAT",
  "BL_MMSE",
  "BL_HVLT4",
  "BL_SDMT",
  "BL_CesdOverall",
  "Pt_decileIRSAD_aus",
  "Pt_rurality_aus",
  "BL_Frailty_DAI50"
)

time_varying_covariates <- c(
  "SmkStatus",
  "SBP_Mean",
  "BMI",
  "MMSE",
  "COWAT",
  "HVLT4",
  "SDMT",
  "CesdOverall",
  "Cancer",
  "CVD_protocol",
  "Live_Alone",
  "Live_Others",
  "Frailty_DAI50"
)
