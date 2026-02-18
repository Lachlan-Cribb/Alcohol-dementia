fit_ensemble <- function(
  data,
  outcome,
  baseline_covs,
  time_varying_covs,
  iter,
  n_lags,
  learners,
  tvar = "s"
) {
  n_times <- max(data$time)

  # Build predictor columns following outcome_form logic
  pred_cols <- c(tvar, baseline_covs)

  # Current time-varying covariates (only at iter 0)
  if (iter == 0) {
    pred_cols <- c(pred_cols, setdiff(time_varying_covs, outcome))
  }

  # Lagged time-varying covariates
  for (var in time_varying_covs) {
    start <- max(1L, iter)
    if (!is.null(n_lags) && var %in% names(n_lags)) {
      end <- min(start + n_lags[[var]] - 1L, n_times - 1L)
    } else {
      end <- n_times - 1L
    }
    if (start <= end) {
      pred_cols <- c(pred_cols, paste0("lag", start:end, "_", var))
    }
  }
  X <- as.data.frame(data[, ..pred_cols])
  print(names(X))
  Y <- data[[outcome]]

  SuperLearner(
    Y = Y,
    X = X,
    id = data$id,
    family = binomial(),
    SL.library = learners,
    verbose = TRUE
  )
}
