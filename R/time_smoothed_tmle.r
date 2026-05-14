# TMLE with pooling over time for fitting nuissance models
smoothed_tmle <- function(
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
  learners = list(c("SL.glm_custom", "All")),
  truncate_threshold = 0.05,
  final_interv_year = NULL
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
  data[, time_num := time]
  times <- sort(unique(data$time_num))
  num_times <- length(times)
  first_time <- times[1]

  # set time to factor
  data[, time := as.factor(time)]

  ## First estimate propensity scores from pooled over time dataset
  data <- estimate_g(
    data,
    time_fixed_covs,
    tv_covs,
    learners = learners,
    truncate_threshold = truncate_threshold,
    final_interv_year = final_interv_year
  )
  weight_cap <- 1 / truncate_threshold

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
  data[at_risk, Y0 := pred_and_update(data[at_risk], "Y", model)]
  data[
    at_risk,
    Y1 := pred_and_update(
      data[at_risk],
      "Y",
      model,
      interv = 1,
      final_interv_year = final_interv_year
    )
  ]

  # set pseudo outcome to 0 if previous event and to 1 if previous competing event
  data[observed, Y0 := fcase(lag1_Y == 0, 0, lag1_D == 1, 1, default = Y0)]
  data[observed, Y1 := fcase(lag1_Y == 0, 0, lag1_D == 1, 1, default = Y1)]

  # Loop through time points
  surv <- list()

  # data.table to store weights (for influence curve and diagnostics)
  weights <- copy(data[, .(id, time_num, A, C, Y, D, prob_A, prob_C, w_C, w_AC)])
  setnames(weights, "time_num", "time")
  weights[, `:=`(
    w_C_truncated = !is.na(w_C) & is.finite(weight_cap) & w_C >= weight_cap,
    w_AC_truncated = !is.na(w_AC) & is.finite(weight_cap) & w_AC >= weight_cap
  )]
  setorder(weights, id, time)

  # initalise list to store predictions (for influence curve)
  preds <- list()
  preds[[1]] <- copy(data[, .(id, time = time_num, Y, Y0, Y1)])
  setorder(preds[[1]], id, time)

  # Sort dataset by id then time
  setorder(data, id, time)

  # Run ICE algorithm, at each iteration standardising over covs at previous time
  for (iter in seq_along(times)) {
    # risk summary
    surv[[iter]] <- data.table(
      time = times[iter],
      Y0 = mean(data[time_num == first_time, Y0]),
      Y1 = mean(data[time_num == first_time, Y1])
    )

    if (iter < num_times) {
      # shift pseudo outcome back in time one, then drop final row
      data[, `:=`(Y0 = shift(Y0, type = "lead"), Y1 = shift(Y1, type = "lead")), by = id]
      remaining_times <- times[seq_len(num_times - iter)]
      data <- data[time_num %in% remaining_times]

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
      data[at_risk, Y0 := pred_and_update(data[at_risk], "Y0", model0)]
      data[
        at_risk,
        Y1 := pred_and_update(
          data[at_risk],
          "Y1",
          model1,
          interv = 1,
          final_interv_year = final_interv_year
        )
      ]

      # set pseudo outcome to 0 if previous event and to 1 if previous competing event
      data[observed, Y0 := fcase(lag1_Y == 0, 0, lag1_D == 1, 1, default = Y0)]
      data[observed, Y1 := fcase(lag1_Y == 0, 0, lag1_D == 1, 1, default = Y1)]

      # store updated predictions
      preds[[iter + 1]] <- copy(data[, .(id, time = time_num, Y0, Y1)])
      setorder(preds[[iter + 1]], id, time)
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

  # reverse survival to risks
  result[, `:=`(Y1 = 1 - Y1, Y0 = 1 - Y0)]

  # formatting results
  result <- melt(result, id.vars = "time", value.name = "estimate", variable.name = "estimand")
  result[, estimand := as.character(estimand)]
  result[, estimand := fcase(estimand == "Y0", "EYA", estimand == "Y1", "EY1", default = estimand)]

  # Add influence curve standard errors and meta-data
  result <- get_IF_SEs(weights, preds, times, result)
  result[, `:=`(method = method, exposure = exposure_value, outcome = outcome_value)]
  result <- result[, .(
    exposure,
    outcome,
    method,
    time,
    estimand,
    estimate,
    std.error,
    conf.low,
    conf.high
  )]

  list(estimates = result, weights = weights)
}

pred_and_update <- function(
  data,
  outcome,
  model,
  interv = NULL,
  final_interv_year = NULL,
  bound = 1e-6
) {
  # vector to store updated predictions
  updated_preds <- vector("numeric", nrow(data))

  # predict and update separately by time
  for (i in sort(unique(data$time))) {
    time_i <- data$time == i
    time_subset <- copy(data[time_i])
    newdata <- copy(time_subset)

    if (!is.null(interv)) {
      if (!is.null(final_interv_year)) {
        newdata[time_num <= final_interv_year, A := interv]
        weights <- time_subset$w_AC
      } else {
        newdata[, A := interv]
        weights <- time_subset$w_AC
      }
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

    # print intercept coefficient from updating model
    print(paste0("update model intercept at time ", i, ": ", coef(update_mod)[1]))

    # updated predictions
    updated_preds[time_i] <- predict(update_mod, newdata = time_subset, type = "response")
  }
  updated_preds
}

estimate_g <- function(
  data,
  time_fixed_covs,
  time_varying_covs,
  learners,
  truncate_threshold,
  final_interv_year = NULL
) {
  # subset that is uncensored and at risk at previous time
  observed <- data$lag1_C == 1 & data$lag1_Y == 1 & data$lag1_D == 0

  # fit treatment model only up to and including final_interv_year
  A_subset <- observed
  if (!is.null(final_interv_year)) {
    A_subset <- A_subset & data$time_num <= final_interv_year
  }

  # Treatment model: P(A_k = 1 | k, Abar, Lbar)
  A_model <- fit_ensemble(
    data[A_subset],
    "A",
    time_fixed_covs,
    c(time_varying_covs, "A"),
    learners = learners,
    family = binomial()
  )

  # dataset for prediction (same column order as superlearner fit)
  sl_newdata <- as.data.frame(data[A_subset][, A_model$varNames, with = FALSE])
  data[A_subset, prob_A := predict(A_model, newdata = sl_newdata, onlySL = TRUE)$pred]

  # print superlearner coefficients
  print(paste0("treatment fit: ", paste0(names(A_model$coef), " ", A_model$coef)))

  # Censoring model: P(C_k = 1 | k, Abar, Lbar)
  C_model <- fit_ensemble(
    data[observed],
    "C",
    time_fixed_covs,
    c(time_varying_covs, "A"),
    learners = learners,
    family = binomial()
  )

  # dataset for prediction (same column order as superlearner fit)
  sl_newdata <- as.data.frame(data[observed][, C_model$varNames, with = FALSE])
  data[observed, prob_C := predict(C_model, newdata = sl_newdata, onlySL = TRUE)$pred]

  # Compute weights and truncate at specified threshold
  setorder(data, id, time_num)
  if (!is.null(final_interv_year)) {
    data[, prob_A_interv := fifelse(time_num <= final_interv_year, prob_A, 1)]
    data[, A_interv := fifelse(time_num <= final_interv_year, A, 1)]
    data[,
      w_AC := pmin(cumprod((A_interv * C) / (prob_A_interv * prob_C)), 1 / truncate_threshold),
      by = id
    ]
  } else {
    data[, w_AC := pmin(cumprod((A * C) / (prob_A * prob_C)), 1 / truncate_threshold), by = id]
  }

  data[, w_C := pmin(cumprod(C / prob_C), 1 / truncate_threshold), by = id]

  data[]
}
