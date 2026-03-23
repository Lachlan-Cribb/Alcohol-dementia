# TMLE with pooling over time for fitting nuissance models
smoothed_tmle <- function(
  data,
  baseline_covs,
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
      baseline_covs = baseline_covs,
      time_varying_covs = time_varying_covs,
      id_col = id_col
    )
  }

  # dataset to long (person period) format
  data <- wide_to_long(
    data = data,
    baseline_covs = baseline_covs,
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

  # predictors for treatment and outcome models
  # current A is excluded when fitting treatment
  tv_covs <- c(time_varying_covs, "A")

  ## First estimate propensity scores from pooled over time dataset
  data <- estimate_g(
    data,
    baseline_covs,
    tv_covs,
    learners = learners,
    has_competing_events = has_competing_events
  )

  ## First iteration (innermost expectation)
  # fit model for observations that are at risk and uncensored
  if (has_competing_events) {
    at_risk <- data$C == 1 & data$lag1_Y == 1 & data$lag1_D == 0
  } else {
    at_risk <- data$C == 1 & data$lag1_Y == 1
  }

  # fit initial pooled over time outcome model
  model <- fit_ensemble(
    data[at_risk],
    "Y",
    baseline_covs,
    tv_covs,
    learners = learners,
    family = binomial()
  )

  # print SuperLearner coefficients
  print(paste0("outcome at iter 0: ", paste0(names(model$coef), " ", model$coef)))

  # predict for those at risk and uncensored at previous time
  observed <- data$lag1_C == 1
  if (has_competing_events) {
    at_risk <- observed & data$lag1_Y == 1 & data$lag1_D == 0
  } else {
    at_risk <- observed & data$lag1_Y == 1
  }

  # Predict under intervention (Y1) and no intervention (Y0)
  data[at_risk, Y0 := pred_and_update(data[at_risk], "Y", model)]
  data[at_risk, Y1 := pred_and_update(data[at_risk], "Y", model, interv = 1)]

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

  # data.table to store weights (for influence curve)
  weights <- copy(data[, .(id, time, w_C, w_AC)])
  setorder(weights, id, time)

  # initalise list to store predictions (for influence curve)
  preds <- list()
  preds[[1]] <- copy(data[, .(id, time, Y, Y0, Y1)])
  setorder(preds[[1]], id, time)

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
      model0 <- fit_ensemble(data[at_risk], "Y0", baseline_covs, tv_covs, learners = learners)
      model1 <- fit_ensemble(data[at_risk], "Y1", baseline_covs, tv_covs, learners = learners)

      # Print superlearner coefficients
      print(paste0("outcome at iter ", l, ": ", paste0(names(model1$coef), " ", model1$coef)))

      # predict for those at risk and uncensored at previous time
      observed <- data$lag1_C == 1
      if (has_competing_events) {
        at_risk <- observed & data$lag1_Y == 1 & data$lag1_D == 0
      } else {
        at_risk <- observed & data$lag1_Y == 1
      }

      # predict under intervention and no intervention, and update based on prop score
      data[at_risk, Y0 := pred_and_update(data[at_risk], "Y0", model0)]
      data[at_risk, Y1 := pred_and_update(data[at_risk], "Y1", model1, interv = 1)]

      # set pseudo outcome to 0 if previous event and to 1 if previous competing event
      if (has_competing_events) {
        data[observed, Y0 := fcase(lag1_Y == 0, 0, lag1_D == 1, 1, default = Y0)]
        data[observed, Y1 := fcase(lag1_Y == 0, 0, lag1_D == 1, 1, default = Y1)]
      } else {
        data[observed, Y0 := fifelse(lag1_Y == 0, 0, Y0)]
        data[observed, Y1 := fifelse(lag1_Y == 0, 0, Y1)]
      }

      # store updated predictions
      preds[[l + 1]] <- copy(data[, .(id, time, Y0, Y1)])
      setorder(preds[[l + 1]], id, time)
    }
  }

  ## Organise and return results
  # meta data
  method <- if (length(learners) == 1) {
    "smoothed_tmle"
  } else {
    "smoothed_tmle_SL"
  }
  exposure_value <- if (is.null(exposure)) "A" else exposure
  outcome_value <- if (is.null(outcome)) "Y" else outcome

  # combine surv estimates across time
  result <- rbindlist(surv)
  result[, time := seq_len(.N)]

  # reverse survival to risks
  result[, `:=`(Y1 = 1 - Y1, Y0 = 1 - Y0)]

  # formatting results
  result <- melt(result, id.vars = "time", value.name = "estimate", variable.name = "estimand")
  result[, estimand := as.character(estimand)]
  result[, estimand := fcase(estimand == "Y0", "EYA", estimand == "Y1", "EY1", default = estimand)]

  # Add influence curve standard errors and meta-data
  result <- get_IF_SEs(weights, weights, preds, max_time, result)
  result[, `:=`(method = method, exposure = exposure_value, outcome = outcome_value)]
  result[, .(exposure, outcome, method, time, estimand, estimate, se)]
}

pred_and_update <- function(data, outcome, model, interv = NULL, bound = 1e-6) {
  # vector to store updated predictions
  updated_preds <- vector("numeric", nrow(data))

  # predict and update separately by time
  for (i in sort(unique(data$time))) {
    time_i <- data$time == i
    time_subset <- copy(data[time_i])
    newdata <- copy(time_subset)

    if (!is.null(interv)) {
      newdata[, A := interv]
      weights <- time_subset$w_AC
    } else {
      weights <- time_subset$w_C
    }

    # Predict from superlearner fit
    sl_newdata <- as.data.frame(newdata[, model$varNames, with = FALSE])
    Q1 <- predict(model, newdata = sl_newdata)$pred
    time_subset[, Q1 := pmin(pmax(Q1, bound), 1 - bound)]

    # updating model
    update_mod <- glm(
      as.formula(paste0(outcome, " ~ 1 + offset(qlogis(Q1))")),
      data = time_subset,
      weights = weights,
      family = quasibinomial()
    )
    updated_preds[time_i] <- predict(update_mod, newdata = time_subset, type = "response")
  }
  updated_preds
}

estimate_g <- function(
  data,
  baseline_covs,
  time_varying_covs,
  learners,
  truncate_threshold = 0.05,
  has_competing_events = TRUE
) {
  # subset that is uncensored and at risk at previous time
  if (has_competing_events) {
    observed <- data$lag1_C == 1 & data$lag1_Y == 1 & data$lag1_D == 0
  } else {
    observed <- data$lag1_C == 1 & data$lag1_Y == 1
  }

  # Treatment model: P(A_k = 1 | k, Abar, Lbar)
  A_model <- fit_ensemble(
    data[observed],
    "A",
    baseline_covs,
    c(time_varying_covs, "A"),
    learners = learners,
    family = binomial()
  )

  # dataset for prediction (same column order as superlearner fit)
  sl_newdata <- as.data.frame(data[observed][, A_model$varNames, with = FALSE])
  data[observed, prob_A := predict(A_model, newdata = sl_newdata, onlySL = TRUE)$pred]
  data[observed, prob_A := pmin(pmax(prob_A, truncate_threshold), 1 - truncate_threshold)]

  # print superlearner coefficients
  print(paste0("treatment fit: ", paste0(names(A_model$coef), " ", A_model$coef)))

  # Censoring model: P(C_k = 1 | k, Abar, Lbar)
  C_model <- fit_ensemble(
    data[observed],
    "C",
    baseline_covs,
    c(time_varying_covs, "A"),
    learners = learners,
    family = binomial()
  )

  # dataset for prediction (same column order as superlearner fit)
  sl_newdata <- as.data.frame(data[observed][, C_model$varNames, with = FALSE])
  data[observed, prob_C := predict(C_model, newdata = sl_newdata, onlySL = TRUE)$pred]
  data[observed, prob_C := pmin(pmax(prob_C, truncate_threshold), 1 - truncate_threshold)]

  # Compute weights and truncate at specified threshold
  data[, w_C := pmin(cumprod(C / prob_C), 1 / truncate_threshold), by = id]
  data[, w_AC := pmin(cumprod((A * C) / (prob_A * prob_C)), 1 / truncate_threshold), by = id]

  data[]
}
