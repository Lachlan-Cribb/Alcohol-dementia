outcome_form <- function(
  time_var,
  outcome,
  baseline_covs,
  time_varying_covs,
  max_time,
  lag_time = 0,
  drop_time = FALSE,
  markov = 0,
  markov_vars = NULL
) {
  if (!drop_time) {
    formula <- as.formula(paste0(
      outcome,
      " ~ ",
      time_var,
      " + I(",
      time_var,
      "^2) + I(",
      time_var,
      "^3) + ",
      paste0(baseline_covs, collapse = " + ")
    ))
  } else {
    formula <- as.formula(paste0(outcome, " ~ ", paste0(baseline_covs, collapse = " + ")))
  }
  # Add current values of time-varying covariates (if unlagged fit)
  if (lag_time == 0) {
    current_covs <- paste0(time_varying_covs, collapse = " + ")
  } else {
    current_covs <- NULL
  }
  lags <- get_lags(
    time_varying_covs,
    lag_time,
    max_time,
    markov = markov,
    markov_vars = markov_vars
  )
  if (nchar(lags) > 0) {
    update(formula, paste0("~ . + ", current_covs, " + ", lags))
  } else {
    update(formula, paste0("~ . + ", current_covs))
  }
}

treatment_form <- function(
  outcome,
  baseline_covs,
  time_varying_covs,
  max_time,
  lag_time,
  markov = 0,
  markov_vars = NULL
) {
  formula <- as.formula(paste0(
    outcome,
    " ~ time + I(time^2) + I(time^3) +",
    paste0(baseline_covs, collapse = " + ")
  ))
  # Add current values of time-varying covariates
  current_covs <- paste0(time_varying_covs, collapse = " + ")
  lags <- get_lags(
    time_varying_covs,
    lag_time,
    max_time,
    markov = markov,
    markov_vars = markov_vars
  )
  if (nchar(lags) > 0) {
    update(formula, paste0("~ . + ", current_covs, " + ", lags))
  } else {
    update(formula, paste0("~ . + ", current_covs))
  }
}

# function for generating covariate models (for NICE).
# Assumes covariate argument provides covariates in temporal order
covariate_form <- function(
  time_var,
  baseline_covs,
  time_varying_covs,
  max_time,
  lag_time = 0,
  markov = 0,
  markov_vars = NULL
) {
  formulas <- list()
  for (i in seq_len(length(time_varying_covs))) {
    outcome <- time_varying_covs[i]
    if (i == 1) {
      same_time_covs <- NULL
    } else {
      same_time_covs <- time_varying_covs[1:(i - 1)]
    }
    base_terms <- paste0(
      time_var,
      " + I(",
      time_var,
      "^2) + I(",
      time_var,
      "^3)"
    )
    if (length(baseline_covs) > 0) {
      base_terms <- paste0(base_terms, " + ", paste0(baseline_covs, collapse = " + "))
    }
    if (length(same_time_covs) > 0) {
      base_terms <- paste0(base_terms, " + ", paste0(same_time_covs, collapse = " + "))
    }
    formula <- as.formula(paste0(outcome, " ~ ", base_terms))
    lags <- get_lags(
      time_varying_covs,
      lag_time,
      max_time,
      markov = markov,
      markov_vars = markov_vars
    )
    if (nchar(lags) > 0) {
      formula <- update(formula, paste0("~ . + ", lags))
    }
    formulas[[i]] <- formula
  }
  do.call(c, formulas)
}

get_lags <- function(
  time_varying_covs,
  lag_time,
  max_time,
  markov,
  markov_vars
) {
  lag_list <- lapply(time_varying_covs, \(var) {
    # limit lags for markov variables
    if (var %in% markov_vars) {
      max_lag <- min(markov + lag_time, max_time - 1)
    } else {
      max_lag <- max_time - 1
    }
    if (max_lag >= 1) {
      lags <- paste0("lag", 1:max_lag, "_", var)
    } else {
      lags <- character(0)
    }
    if (lag_time > 1 && length(lags) >= lag_time - 1) {
      lags <- lags[-(1:(lag_time - 1))]
    }
    lags
  })
  paste0(unlist(lag_list), collapse = " + ")
}
