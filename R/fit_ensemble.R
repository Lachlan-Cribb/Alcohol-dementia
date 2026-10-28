fit_ensemble <- function(
  data,
  outcome,
  time_fixed_covs,
  time_varying_covs,
  learners,
  tvar = "time",
  folds = 10,
  family = quasibinomial()
) {
  data <- copy(data)

  # Predictor columns include time, BL covs, time-varying covs, and excludes the outcome
  pred_cols <- c(tvar, time_fixed_covs, setdiff(time_varying_covs, outcome))
  pred_cols <- intersect(pred_cols, names(data))

  # Add history variables like lags, cumavg, etc to predictor column set
  history_cols <- character(0)
  if (length(time_varying_covs) > 0) {
    cov_pattern <- paste(time_varying_covs, collapse = "|")
    history_cols <- grep(
      paste0("^lag[0-9]+_(", cov_pattern, ")$|^(cumsum|cumavg)_(", cov_pattern, ")$"),
      names(data),
      value = TRUE
    )
  }
  pred_cols <- unique(c(pred_cols, history_cols))

  # Omit constant predictors only for this fit (including all-padding early lags).
  # Keep the original history columns available for subsequent regressions.
  varying <- vapply(data[, ..pred_cols], uniqueN, integer(1)) > 1L
  pred_cols <- pred_cols[varying]

  # data for prediction
  X <- as.data.frame(data[, ..pred_cols])
  Y <- data[[outcome]]

  # Remove glmnet learners for quasibinomial family (not supported)
  if (family$family == "quasibinomial") {
    learners <- Filter(function(l) !grepl("elasticnet|glmnet", l[1]), learners)
  }

  SuperLearner(
    Y = Y,
    X = X,
    id = data$id,
    family = family,
    SL.library = learners,
    cvControl = list(V = folds)
  )
}
