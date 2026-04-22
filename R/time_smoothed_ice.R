# Smoothed over time ICE g-formula
smoothed_ice <- function(
  data,
  time_fixed_covs,
  time_varying_covs,
  cov_histories,
  exposure = NULL,
  cens = NULL,
  compete = NULL,
  outcome = NULL,
  id_col = "id",
  has_competing_events = TRUE,
  skip_AV2 = TRUE,
  shift_events_forward_one = TRUE,
  learners = list(c("SL.glm_custom", "All"))
) {
  # If outcome parameters provided, prepare data; otherwise assume already prepared
  # Sets column names for outcome, treatment, censoring to Y, A, C, etc
  if (!is.null(outcome)) {
    data <- prepare_for_est(
      data,
      exposure = exposure,
      cens = cens,
      compete = compete,
      outcome = outcome,
      time_fixed_covs = time_fixed_covs,
      time_varying_covs = time_varying_covs,
      id_col = id_col
    )
  }

  # dataset to long (person period) format
  data <- wide_to_long(
    data = data,
    time_fixed_covs = time_fixed_covs,
    time_varying_covs = time_varying_covs,
    at_risk_conditional = FALSE,
    skip_AV2 = skip_AV2,
    shift_events_forward_one = shift_events_forward_one,
    has_competing_events = has_competing_events
  )

  # final time point
  max_time <- length(unique(data$time))

  # reverse censoring and outcome (for consistency with Diaz paper)
  data[, `:=`(C = 1 - C, Y = 1 - Y)]

  # set uncensored (C=1) if event or competing event occurred — observed, not censored
  if (has_competing_events) {
    data[, C := fcase(D == 1 | Y == 0, 1, default = C)]
  } else {
    data[, C := fifelse(Y == 0, 1, C)]
  }

  # add covariate histories to data
  gen_history(data, cov_histories, "id", "time")

  # add event lags to data
  data <- create_lags(data, c("C", "Y"), fill = 1)
  if (has_competing_events) {
    data <- create_lags(data, "D", fill = 0)
  }

  # predictors for outcome models
  tv_covs <- c(time_varying_covs, "A")

  ## First iteration (innermost expectation)
  # fit model for observations that are at risk and uncensored
  if (has_competing_events) {
    at_risk <- data$C == 1 & data$lag1_Y == 1 & data$lag1_D == 0
  } else {
    at_risk <- data$C == 1 & data$lag1_Y == 1
  }

  # fit initial pooled over time outcome model
  # ensemble only includes glm fit
  model <- fit_ensemble(
    data[at_risk],
    "Y",
    time_fixed_covs,
    tv_covs,
    learners = learners,
    family = binomial()
  )

  # predict for those at risk and uncensored at previous time
  observed <- data$lag1_C == 1
  if (has_competing_events) {
    at_risk <- observed & data$lag1_Y == 1 & data$lag1_D == 0
  } else {
    at_risk <- observed & data$lag1_Y == 1
  }

  # Predict under intervention (Y1) and no intervention (Y0)
  data[at_risk, Y0 := get_preds(data[at_risk], model)]
  data[at_risk, Y1 := get_preds(data[at_risk], model, interv = 1)]

  # set pseudo outcome to 0 if previous event and to 1 if previous competing event
  if (has_competing_events) {
    data[observed, Y0 := fcase(lag1_Y == 0, 0, lag1_D == 1, 1, default = Y0)]
    data[observed, Y1 := fcase(lag1_Y == 0, 0, lag1_D == 1, 1, default = Y1)]
  } else {
    data[observed, Y0 := fifelse(lag1_Y == 0, 0, Y0)]
    data[observed, Y1 := fifelse(lag1_Y == 0, 0, Y1)]
  }

  # Loop through time points
  times <- seq_along(unique(data$time))
  surv <- list()

  # Sort dataset by id then time
  setorder(data, id, time)

  # Run ICE algorithm, at each iteration standardising over covs at previous time
  for (l in times) {
    # risk summary
    surv[[l]] <- data.table(
      Y0 = mean(data[time == 1, Y0]),
      Y1 = mean(data[time == 1, Y1])
    )

    if (l < max_time) {
      # shift pseudo outcome back in time one, then drop final row
      data[, `:=`(Y0 = shift(Y0, type = "lead"), Y1 = shift(Y1, type = "lead")), by = id]
      data <- data[time <= max_time - l]

      # Remove redundant lag variables
      remove_redundant_lags(data, cov_histories, iter = l, final_time = max_time)

      # Fit models for those at risk and uncensored
      if (has_competing_events) {
        at_risk <- data$C == 1 & data$lag1_Y == 1 & data$lag1_D == 0
      } else {
        at_risk <- data$C == 1 & data$lag1_Y == 1
      }

      # Fit outcome models for each pseudo-outcome
      model0 <- fit_ensemble(data[at_risk], "Y0", time_fixed_covs, tv_covs, learners = learners)
      model1 <- fit_ensemble(data[at_risk], "Y1", time_fixed_covs, tv_covs, learners = learners)

      # predict for those at risk and uncensored at previous time
      observed <- data$lag1_C == 1
      if (has_competing_events) {
        at_risk <- observed & data$lag1_Y == 1 & data$lag1_D == 0
      } else {
        at_risk <- observed & data$lag1_Y == 1
      }

      # predict under intervention and no intervention, and update based on prop score
      data[at_risk, Y0 := get_preds(data[at_risk], model0)]
      data[at_risk, Y1 := get_preds(data[at_risk], model1, interv = 1)]

      # set pseudo outcome to 0 if previous event and to 1 if previous competing event
      if (has_competing_events) {
        data[observed, Y0 := fcase(lag1_Y == 0, 0, lag1_D == 1, 1, default = Y0)]
        data[observed, Y1 := fcase(lag1_Y == 0, 0, lag1_D == 1, 1, default = Y1)]
      } else {
        data[observed, Y0 := fifelse(lag1_Y == 0, 0, Y0)]
        data[observed, Y1 := fifelse(lag1_Y == 0, 0, Y1)]
      }
    }
  }

  ## Organise and return results
  # meta data
  method <- "smoothed_ice"
  exposure_value <- if (is.null(exposure)) "A" else exposure
  outcome_value <- if (is.null(outcome)) "Y" else outcome

  # combine surv estimates across time
  result <- rbindlist(surv)
  result[, time := seq_len(.N)]

  # reverse survival to risks
  result[, `:=`(Y1 = 1 - Y1, Y0 = 1 - Y0)]
  result[, RR := Y1 / Y0]

  # formatting results
  result <- melt(result, id.vars = "time", value.name = "estimate", variable.name = "estimand")
  result[, estimand := as.character(estimand)]
  result[, estimand := fcase(estimand == "Y0", "EYA", estimand == "Y1", "EY1", default = estimand)]
  result[, `:=`(method = method, exposure = exposure_value, outcome = outcome_value)]
  result[, .(exposure, outcome, method, time, estimand, estimate)]
}

get_preds <- function(data, model, interv = NULL) {
  # predict under intervention
  newdata <- copy(data)

  if (!is.null(interv)) {
    newdata[, A := interv]
  }

  # Predict from superlearner fit
  sl_newdata <- as.data.frame(newdata[, model$varNames, with = FALSE])
  predict(model, newdata = sl_newdata)$pred
}
