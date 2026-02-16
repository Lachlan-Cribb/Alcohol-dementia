outcome_form <- function(
  tvar,
  outcome,
  baseline,
  time_varying,
  n_times,
  iter = 0,
  n_lags = NULL
) {
  formula <- as.formula(paste0(
    outcome,
    " ~ ",
    tvar,
    " + I(",
    tvar,
    "^2) + I(",
    tvar,
    "^3) + ",
    paste0(baseline, collapse = " + ")
  ))
  # Add current values of time-varying covariates (if unlagged fit)
  if (iter == 0) {
    current_covs <- paste0(time_varying, collapse = " + ")
  } else {
    current_covs <- NULL
  }
  lags <- get_lags(
    time_varying,
    iter,
    n_times,
    n_lags = n_lags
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
  tvar,
  baseline,
  time_varying,
  n_times,
  iter = 0,
  n_lags = NULL
) {
  formulas <- list()
  for (i in seq_len(length(time_varying))) {
    outcome <- time_varying[i]
    if (i == 1) {
      same_time_covs <- NULL
    } else {
      same_time_covs <- time_varying[1:(i - 1)]
    }
    base_terms <- paste0(
      tvar,
      " + I(",
      tvar,
      "^2) + I(",
      tvar,
      "^3)"
    )
    if (length(baseline) > 0) {
      base_terms <- paste0(base_terms, " + ", paste0(baseline, collapse = " + "))
    }
    if (length(same_time_covs) > 0) {
      base_terms <- paste0(base_terms, " + ", paste0(same_time_covs, collapse = " + "))
    }
    formula <- as.formula(paste0(outcome, " ~ ", base_terms))
    lags <- get_lags(
      time_varying,
      iter,
      n_times,
      n_lags = n_lags
    )
    if (nchar(lags) > 0) {
      formula <- update(formula, paste0("~ . + ", lags))
    }
    formulas[[i]] <- formula
  }
  do.call(c, formulas)
}

get_lags <- function(
  time_varying,
  iter,
  n_times,
  n_lags = NULL
) {
  lag_list <- lapply(seq_along(time_varying), \(i) {
    var <- time_varying[i]
    start <- max(1L, iter)
    if (!is.null(n_lags) && var %in% names(n_lags)) {
      end <- min(start + n_lags[[var]] - 1L, n_times - 1L)
    } else {
      end <- n_times - 1L
    }
    if (start <= end) {
      paste0("lag", start:end, "_", var)
    } else {
      character(0)
    }
  })
  paste0(unlist(lag_list), collapse = " + ")
}
