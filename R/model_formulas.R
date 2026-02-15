outcome_form <- function(
  time_var,
  outcome,
  baseline_covs,
  time_varying_covs,
  max_time,
  lag_time = 0,
  drop_time = FALSE,
  num_lags = NULL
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
    num_lags = num_lags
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
  num_lags = NULL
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
      num_lags = num_lags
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
  num_lags = NULL
) {
  lag_list <- lapply(seq_along(time_varying_covs), \(i) {
    var <- time_varying_covs[i]
    start <- max(1L, lag_time)
    if (!is.null(num_lags) && var %in% names(num_lags)) {
      end <- min(start + num_lags[[var]] - 1L, max_time - 1L)
    } else {
      end <- max_time - 1L
    }
    if (start <= end) {
      paste0("lag", start:end, "_", var)
    } else {
      character(0)
    }
  })
  paste0(unlist(lag_list), collapse = " + ")
}
