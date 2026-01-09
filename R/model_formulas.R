outcome_formula <- function(
  outcome,
  bl_covs,
  covs,
  time,
  final_exposure_time,
  lag_time
) {
  formula <- as.formula(paste0(
    outcome,
    "~ time + I(time^2) + I(time^3) +",
    paste0(bl_covs, collapse = " + ")
  ))
  lags <- get_lags(covs, time, final_exposure_time, lag_time, markov = 1)
  update(formula, paste0("~ . + ", lags))
}

get_lags <- function(covs, time, final_exposure_time, lag_time, markov) {
  markov_vars <- c("CVD_protocol", "Cancer")
  if (time == 0) {
    paste0("A + ", paste0(covs, collapse = " + "))
  } else {
    tv_vars <- c("A", covs)
    lag_list <- lapply(tv_vars, \(var) {
      # limit lags for markov variables
      if (var %in% markov_vars) {
        max_lag <- min(markov + lag_time, time - 1)
      } else {
        max_lag <- max((time - 1), 1)
      }
      if (max_lag >= 1) {
        lags <- paste0("lag", 1:max_lag, "_", var)
      } else {
        lags <- character(0)
      }
      all_vars <- c(var, lags)
      if (time > final_exposure_time) {
        lag_time <- max(time - final_exposure_time, lag_time)
      }
      if (lag_time > 0) {
        all_vars <- all_vars[-(1:lag_time)]
      }
      all_vars
    })
    paste0(unlist(lag_list), collapse = " + ")
  }
}
