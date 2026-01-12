outcome_form <- function(
  outcome,
  bl_covs,
  covs,
  final_time,
  lag_time
) {
  formula <- as.formula(paste0(
    outcome,
    "~ time + I(time^2) + I(time^3) +",
    paste0(bl_covs, collapse = " + ")
  ))
  lags <- get_lags(covs, lag_time, final_time, markov = 2)
  update(formula, paste0("~ . + ", lags))
}

treatment_form <- function(
  outcome,
  bl_covs,
  covs,
  final_time,
  lag_time,
  type = c("numer", "denom")
) {
  if (type == "numer") {
    lags <- paste0("lag", 1:(final_time - 1), "_A")
    formula <- as.formula(
      paste0(
        outcome,
        " ~ time + I(time^2) + I(time^3) +",
        paste0(lags, collapse = " + ")
      )
    )
    formula
  } else {
    formula <- as.formula(paste0(
      outcome,
      " ~ time + I(time^2) + I(time^3) +",
      paste0(bl_covs, collapse = " + ")
    ))
    lags <- get_lags(covs, lag_time, final_time, markov = 2)
    update(formula, paste0("~ . + ", lags))
  }
}

get_lags <- function(covs, lag_time, final_time, markov) {
  markov_vars <- c("CVD_protocol", "Cancer")
  tv_vars <- c("A", covs)
  lag_list <- lapply(tv_vars, \(var) {
    # limit lags for markov variables
    if (var %in% markov_vars) {
      max_lag <- min(markov + lag_time, final_time - 1)
    } else {
      max_lag <- final_time - 1
    }
    if (max_lag >= 1) {
      lags <- paste0("lag", 1:max_lag, "_", var)
    } else {
      lags <- character(0)
    }
    all_vars <- c(var, lags)
    if (lag_time > 0) {
      all_vars <- all_vars[-(1:lag_time)]
    }
    all_vars
  })
  paste0(unlist(lag_list), collapse = " + ")
}
