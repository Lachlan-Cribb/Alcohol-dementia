# ICE g-formula
smoothed_tmle <- function(
  data,
  baseline_covs,
  time_varying_covs,
  skip_AV2 = TRUE,
  shift_events_forward_one = TRUE,
  num_lags = NULL,
  superlearner = FALSE,
  learners = NULL
) {
  # dataset to long (person period) format
  data <- wide_to_long(
    data = data,
    baseline_covs = baseline_covs,
    time_varying_covs = time_varying_covs,
    at_risk_conditional = FALSE,
    skip_AV2 = skip_AV2,
    shift_events_forward_one = shift_events_forward_one
  )
  max_time <- length(unique(data$time))

  # reverse censoring and outcome (for consistency with Diaz paper)
  data[, `:=`(C = 1 - C, Y = 1 - Y)]

  # set uncensored (C=1) if event or competing event occurred — observed, not censored
  data[, C := fcase(D == 1 | Y == 0, 1, default = C)]

  # s for tracking iterations (see Sussman paper)
  data[, s := time]

  # add lags to data
  data <- create_lags(data, c(time_varying_covs, c("A", "D")), fill = 0)
  data <- create_lags(data, c("C", "Y"), fill = 1)

  # set up number of lags for each covariate
  if (!is.null(num_lags)) {
    names(num_lags) <- time_varying_covs
  }

  ## First estimate propensity scores from pooled over time dataset
  C_covs <- c(time_varying_covs, "A")
  data <- estimate_g(
    data,
    baseline_covs,
    time_varying_covs,
    C_covs,
    max_time,
    num_lags,
    superlearner = superlearner,
    learners = learners
  )

  # add lags of weights to data
  data <- create_lags(data, c("w_C", "w_AC"), fill = 1)

  ## First iteration (innermost expectation)
  tv_covs <- c(time_varying_covs, "A")

  ## fit model for observations that are at risk and uncensored
  at_risk <- data$C == 1 & data$lag1_Y == 1 & data$lag1_D == 0
  if (superlearner) {
    model <- fit_ensemble(
      data[at_risk],
      "Y",
      baseline_covs,
      tv_covs,
      iter = 0,
      n_lags = num_lags,
      learners = learners
    )
    print(paste0("outcome at iter 0: ", paste0(names(model$coef), " ", model$coef)))
  } else {
    form <- outcome_form("s", "Y", baseline_covs, tv_covs, max_time, n_lags = num_lags)
    model <- glm(form, data = data[at_risk], family = quasibinomial())
  }

  # predict for those at risk and uncensored at previous time
  observed <- data$lag1_C == 1
  at_risk <- observed & data$lag1_Y == 1 & data$lag1_D == 0
  at_risk[is.na(at_risk)] <- TRUE
  data[at_risk, Y0 := predict_and_update(data[at_risk], outcome = "Y", iter = 0, model)]
  data[
    at_risk,
    Y1 := predict_and_update(data[at_risk], outcome = "Y", iter = 0, model, intervention = 1)
  ]

  # set pseudo outcome to 0 if previous event and to 1 if previous competing event
  data[observed, Y0 := fcase(lag1_Y == 0, 0, lag1_D == 1, 1, default = Y0)]
  data[observed, Y1 := fcase(lag1_Y == 0, 0, lag1_D == 1, 1, default = Y1)]

  # Loop through time points
  times <- seq_along(unique(data$time))
  risk <- list()
  for (l in times) {
    # risk summary
    risk[[l]] <- data.table(
      Y0 = mean(data[s == 1, Y0]),
      Y1 = mean(data[s == 1, Y1])
    )
    if (l < max_time) {
      # correct s for absence of time == 2 (ASPREE-specific: AV2 was not collected)
      # NOTE: assumes exactly one time point is missing after time=1; not general
      if (skip_AV2) {
        data[, s := ifelse(time > 1 & time <= l + 2, time - l - 1, time - l)]
      } else {
        data[, s := time - l]
      }

      # Get lagged indicators for at-risk status and events
      data[, `:=`(
        C_s = get(paste0("lag", l + 1, "_C")),
        C_s1 = get(paste0("lag", l, "_C")),
        Y_s = get(paste0("lag", l + 1, "_Y")),
        D_s = get(paste0("lag", l + 1, "_D"))
      )]

      # subset to those with s > 0
      data <- data[s > 0]

      # Fit models for those at risk and uncensored
      at_risk <- data$C_s1 == 1 & data$Y_s == 1 & data$D_s == 0
      if (superlearner) {
        model0 <- fit_ensemble(
          data[at_risk],
          "Y0",
          baseline_covs,
          tv_covs,
          iter = l,
          n_lags = num_lags,
          learners = learners
        )
        model1 <- fit_ensemble(
          data[at_risk],
          "Y1",
          baseline_covs,
          tv_covs,
          iter = l,
          n_lags = num_lags,
          learners = learners
        )
        print(paste0("outcome at iter ", l, ": ", paste0(names(model1$coef), " ", model1$coef)))
      } else {
        # model formulas
        form0 <- outcome_form("s", "Y0", baseline_covs, tv_covs, max_time, l, n_lags = num_lags)
        form1 <- update(form0, Y1 ~ .)

        # drop time if final iteration
        if (l == max_time - 1) {
          form0 <- update(form0, Y0 ~ . - s - I(s^2) - I(s^3))
          form1 <- update(form1, Y1 ~ . - s - I(s^2) - I(s^3))
        }
        model0 <- glm(form0, data = data[at_risk], family = quasibinomial())
        model1 <- glm(form1, data = data[at_risk], family = quasibinomial())
      }

      # predict for those at risk and uncensored at previous time
      observed <- data$C_s == 1
      at_risk <- observed & data$Y_s == 1 & data$D_s == 0
      at_risk[is.na(at_risk)] <- TRUE
      data[at_risk, Y0 := predict_and_update(data[at_risk], outcome = "Y0", iter = l, model0)]
      data[
        at_risk,
        Y1 := predict_and_update(data[at_risk], outcome = "Y1", iter = l, model1, intervention = 1)
      ]

      # set pseudo outcome to 0 if previous event and to 1 if previous competing event
      data[observed, Y0 := fcase(Y_s == 0, 0, D_s == 1, 1, default = Y0)]
      data[observed, Y1 := fcase(Y_s == 0, 0, D_s == 1, 1, default = Y1)]
    }
  }
  result <- rbindlist(risk)
  result[, time := seq_len(.N)]
  result[, `:=`(Y1 = 1 - Y1, Y0 = 1 - Y0)]
  result[, RR := Y1 / Y0]
  result <- melt(result, id.vars = "time", value.name = "estimate", variable.name = "estimand")
  result[, estimand := as.character(estimand)]
  result[, estimand := fcase(estimand == "Y0", "EYA", estimand == "Y1", "EY1", default = estimand)]
  result[, method := "smoothed_tmle"]
  setorder(result, time)
  result[, .(method, time, estimand, estimate)]
}

predict_and_update <- function(
  data,
  outcome,
  iter,
  model,
  intervention = NULL
) {
  updated_preds <- vector("numeric", nrow(data))
  for (i in seq_len(max(data$s))) {
    time_i <- data$s == i
    if (!any(time_i)) next
    time_subset <- copy(data[time_i])
    newdata <- copy(time_subset)

    # intervene on all A's from previous time points
    if (iter == 0 && i == 1) {
      intervene_cols <- "A"
    } else if (iter == 0 && i > 1) {
      intervene_cols <- c("A", paste0("lag", 1:(i - 1), "_A"))
    } else {
      intervene_cols <- paste0("lag", iter:(iter + i - 1), "_A")
    }
    # Set treatment to 1 for "always treat" intervention
    if (!is.null(intervention)) {
      if (iter == 0) {
        weights <- time_subset$w_AC
      } else {
        weights <- time_subset[[paste0("lag", iter, "_w_AC")]]
      }
      newdata[, (intervene_cols) := intervention]
    } else {
      # leave treatment unchanged for natural course
      if (iter == 0) {
        weights <- time_subset$w_C
      } else {
        weights <- time_subset[[paste0("lag", iter, "_w_C")]]
      }
    }
    if (inherits(model, "SuperLearner")) {
      sl_newdata <- as.data.frame(newdata[, model$varNames, with = FALSE])
      time_subset[, Q1 := predict(model, newdata = sl_newdata)$pred]
    } else {
      time_subset[, Q1 := predict(model, newdata = newdata, type = "response")]
    }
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
  A_covs,
  C_covs,
  max_time,
  n_lags = NULL,
  superlearner,
  learners,
  truncate_threshold = 0.05
) {
  # subset that is uncensored and at risk at previous time
  observed <- data$lag1_C == 1 & data$lag1_Y == 1 & data$lag1_D == 0

  # Treatment model: P(A_k = 1 | k, Abar, Lbar)
  if (superlearner) {
    A_model <- fit_ensemble(
      data[observed],
      "A",
      baseline_covs,
      c(A_covs, "A"),
      iter = 0,
      n_lags = n_lags,
      learners = learners
    )
    sl_newdata <- as.data.frame(data[observed][, A_model$varNames, with = FALSE])
    data[observed, prob_A := predict(A_model, newdata = sl_newdata, onlySL = TRUE)$pred]
    print(paste0("treatment fit: ", paste0(names(A_model$coef), " ", A_model$coef)))
  } else {
    A_lags <- paste0("lag", 1:(max_time - 1), "_A")
    A_form <- outcome_form("s", "A", baseline_covs, A_covs, max_time, n_lags = n_lags)
    A_form <- update(A_form, reformulate(c(".", A_lags)))
    A_model <- glm(A_form, data = data[observed], family = binomial())
    data[observed, prob_A := predict(A_model, newdata = data[observed], type = "response")]
  }

  # Censoring model: P(C_k = 1 | k, Abar, Lbar)
  if (superlearner) {
    C_model <- fit_ensemble(
      data[observed],
      "C",
      baseline_covs,
      C_covs,
      iter = 0,
      n_lags = n_lags,
      learners = learners
    )
    sl_newdata <- as.data.frame(data[observed][, C_model$varNames, with = FALSE])
    data[observed, prob_C := predict(C_model, newdata = sl_newdata, onlySL = TRUE)$pred]
  } else {
    C_form <- outcome_form("s", "C", baseline_covs, C_covs, max_time, iter = 0, n_lags = n_lags)
    C_model <- glm(C_form, data = data[observed], family = binomial())
    data[observed, prob_C := predict(C_model, newdata = data[observed], type = "response")]
  }

  # Calculate truncated weights
  data[, w_C := pmin(cumprod(C / prob_C), 1 / truncate_threshold), by = id]
  data[, w_AC := pmin(cumprod((A * C) / (prob_A * prob_C)), 1 / truncate_threshold), by = id]

  data[]
}
