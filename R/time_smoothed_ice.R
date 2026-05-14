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
  skip_AV2 = TRUE,
  shift_events_forward_one = TRUE,
  learners = list(c("SL.glm_custom", "All"))
) {
  data <- copy(data)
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
    shift_events_forward_one = shift_events_forward_one
  )

  # reverse censoring and outcome (for consistency with Diaz paper)
  data[, `:=`(C = 1 - C, Y = 1 - Y)]

  # set uncensored (C=1) if event or competing event occurred
  data[, C := fcase(D == 1 | Y == 0, 1, default = C)]

  # add covariate histories to data
  gen_history(data, cov_histories, "id", "time")

  # add event lags to data
  data <- create_lags(data, c("C", "Y"), fill = 1)
  data <- create_lags(data, "D", fill = 0)

  # predictors for treatment and outcome models
  # current A is excluded when fitting treatment
  tv_covs <- c(time_varying_covs, "A")

  # Remove pre-baseline rows from dataset
  data <- data[time >= 1]

  # Time indexing
  times <- sort(unique(data$time))
  num_times <- length(times)
  first_time <- times[1]

  # set time to factor
  data[, time := as.factor(time)]

  ## First iteration (innermost expectation)
  # fit model for observations that are at risk and uncensored
  at_risk <- data$C == 1 & data$lag1_Y == 1 & data$lag1_D == 0

  # fit initial pooled over time outcome model
  model <- fit_ensemble(
    data[at_risk],
    "Y",
    time_fixed_covs,
    tv_covs,
    learners = learners,
    family = binomial()
  )

  # print SuperLearner coefficients
  print(paste0("outcome at iter 0: ", paste0(names(model$coef), " ", model$coef)))

  # predict for those at risk and uncensored at previous time
  observed <- data$lag1_C == 1
  at_risk <- observed & data$lag1_Y == 1 & data$lag1_D == 0

  # Predict under intervention (Y1) and no intervention (Y0)
  data[at_risk, Y0 := get_preds(data[at_risk], model)]
  data[at_risk, Y1 := get_preds(data[at_risk], model, interv = 1)]

  # set pseudo outcome to 0 if previous event and to 1 if previous competing event
  data[observed, Y0 := fcase(lag1_Y == 0, 0, lag1_D == 1, 1, default = Y0)]
  data[observed, Y1 := fcase(lag1_Y == 0, 0, lag1_D == 1, 1, default = Y1)]

  # Loop through time points
  surv <- list()

  # Sort dataset by id then time
  setorder(data, id, time)

  # Run ICE algorithm, at each iteration standardising over covs at previous time
  for (iter in seq_along(times)) {
    # risk summary
    surv[[iter]] <- data.table(
      time = times[iter],
      Y0 = mean(data[time == first_time, Y0]),
      Y1 = mean(data[time == first_time, Y1])
    )

    if (iter < num_times) {
      # shift pseudo outcome back in time one, then drop final row
      data[, `:=`(Y0 = shift(Y0, type = "lead"), Y1 = shift(Y1, type = "lead")), by = id]
      remaining_times <- times[seq_len(num_times - iter)]
      data <- data[time %in% remaining_times]

      # Remove redundant lag variables
      remove_redundant_lags(data, cov_histories, iter = iter, final_time = num_times)

      # drop redundant time factor levels
      data[, time := droplevels(time)]

      # If final iteration, drop time variable (only one level)
      if (length(unique(data$time)) == 1) {
        data[, time := NULL]
      }

      # Fit models for those at risk and uncensored
      at_risk <- data$C == 1 & data$lag1_Y == 1 & data$lag1_D == 0

      # Fit outcome models for each pseudo-outcome
      model0 <- fit_ensemble(data[at_risk], "Y0", time_fixed_covs, tv_covs, learners = learners)
      model1 <- fit_ensemble(data[at_risk], "Y1", time_fixed_covs, tv_covs, learners = learners)

      # Print superlearner coefficients
      print(paste0("outcome at iter ", iter, ": ", paste0(names(model1$coef), " ", model1$coef)))

      # Add time back in (dropped for final iteration)
      if (!"time" %in% names(data)) {
        data[, time := 1]
      }

      # predict for those at risk and uncensored at previous time
      observed <- data$lag1_C == 1
      at_risk <- observed & data$lag1_Y == 1 & data$lag1_D == 0

      # predict under intervention and no intervention, and update based on prop score
      data[at_risk, Y0 := get_preds(data[at_risk], model0)]
      data[at_risk, Y1 := get_preds(data[at_risk], model1, interv = 1)]

      # set pseudo outcome to 0 if previous event and to 1 if previous competing event
      data[observed, Y0 := fcase(lag1_Y == 0, 0, lag1_D == 1, 1, default = Y0)]
      data[observed, Y1 := fcase(lag1_Y == 0, 0, lag1_D == 1, 1, default = Y1)]
    }
  }

  ## Organise and return results
  # meta data
  method <- "smoothed_ice"
  exposure_value <- if (is.null(exposure)) "A" else exposure
  outcome_value <- if (is.null(outcome)) "Y" else outcome

  # combine surv estimates across time
  result <- rbindlist(surv)

  # reverse survival to risks
  result[, `:=`(Y1 = 1 - Y1, Y0 = 1 - Y0)]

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
