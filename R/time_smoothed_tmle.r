# ICE g-formula
smoothed_tmle <- function(
  data,
  baseline_covs,
  time_varying_covs,
  skip_AV2 = TRUE,
  shift_events_forward_one = TRUE,
  num_lags = NULL,
  superlearner = FALSE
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

  # set censoring to zero if earlier event
  data[, C := fcase(D == 1 | Y == 0, 1, default = C)]

  # create indicator for being at risk
  data[, N := fifelse(shift(Y, fill = 1) == 1 & shift(D, fill = 0) == 0, 1, 0), by = id]

  # add lags to data
  data <- create_lags(data, c(time_varying_covs, c("A", "D")), fill = 0)
  data <- create_lags(data, c("N", "C", "Y"), fill = 1)

  # set up number of lags for each covariate
  tv_covs <- c(time_varying_covs, "A")
  if (!is.null(num_lags)) {
    names(num_lags) <- time_varying_covs
  }

  # Compute IPW's from pooled over time model
  C_covs <- c(time_varying_covs, "A")
  data <- estimate_g(data, baseline_covs, time_varying_covs, C_covs, max_time, num_lags)$data

  ## First iteration (innermost expectation)
  l <- 0
  data[, s := time]

  # Initial outcome model fit
  form <- outcome_form(
    "time",
    "Y",
    baseline_covs,
    tv_covs,
    max_time,
    n_lags = num_lags
  )
  # fit model for observations that are at risk and uncensored
  subset <- data$C == 1 & data$N == 1 & data$D == 0
  model <- glm(form, data = data[subset], family = binomial())

  # predict for those uncensored at previous time and with no event
  observed <- data$lag1_C == 1
  data[observed, Y0 := predict_and_update(data[observed], outcome = "Y", iter = l, model)]
  data[
    observed,
    Y1 := predict_and_update(data[observed], outcome = "Y", iter = l, model, intervention = 1)
  ]
  # set pseudo outcome to 0 if previoue event and to 1 if previous competing event
  data[observed, Y0 := fcase(lag1_Y == 0, 0, D == 1, 1, default = Y0)]
  data[observed, Y1 := fcase(lag1_Y == 0, 0, D == 1, 1, default = Y1)]

  # Loop through time points
  times <- seq_along(unique(data$time))
  risk <- list()
  for (l in times) {
    # risk summary
    risk[[l]] <- data.table(
      Y0 = mean(data[s == 1, Y0]),
      Y1 = mean(data[s == 1, Y1])
    )
    # loop backwards through time points
    if (l < max_time) {
      # correct s for absence of time == 2
      if (skip_AV2) {
        data[, s := ifelse(time > 1 & time <= l + 2, time - l - 1, time - l)]
      } else {
        data[, s := time - l]
      }

      # model formulas
      form0 <- outcome_form(
        "s",
        "Y0",
        baseline_covs,
        tv_covs,
        max_time,
        l,
        n_lags = num_lags
      )
      form1 <- update(form0, Y1 ~ .)

      # drop time if final iteration
      if (l == max_time - 1) {
        form0 <- update(form0, Y0 ~ . - s - I(s^2) - I(s^3))
        form1 <- update(form1, Y1 ~ . - s - I(s^2) - I(s^3))
      }

      # Get lagged indicators for at-risk status and events
      data[, `:=`(
        N_s = get(paste0("lag", l, "_N")),
        C_s = get(paste0("lag", l + 1, "_C")),
        C_s1 = get(paste0("lag", l, "_C")),
        Y_s = get(paste0("lag", l + 1, "_Y")),
        D_s1 = get(paste0("lag", l, "_D"))
      )]

      # subset to those with s > 0
      data <- data[s > 0]

      # Fit models
      subset <- data$C_s1 == 1 & data$N_s == 1 & data$D_s1 == 0
      model0 <- glm(form0, data = data[subset], family = quasibinomial())
      model1 <- glm(form1, data = data[subset], family = quasibinomial())

      # predict for those uncensored at previous time and with no event
      observed <- data$C_s == 1
      data[observed, Y0 := predict_and_update(data[observed], outcome = "Y0", iter = l, model0)]
      data[
        observed,
        Y1 := predict_and_update(data[observed], outcome = "Y1", iter = l, model1, intervention = 1)
      ]
      # set pseudo outcome to 0 if previoue event and to 1 if previous competing event
      data[observed, Y0 := fcase(Y_s == 0, 0, D_s1 == 1, 1, default = Y0)]
      data[observed, Y1 := fcase(Y_s == 0, 0, D_s1 == 1, 1, default = Y1)]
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
    time_subset <- data[time_i]
    newdata <- copy(time_subset)
    intervene_cols <- grep("^A$|_A$", names(data), value = TRUE)
    # Set treatment to 1 for "always treat" intervention
    if (!is.null(intervention)) {
      weights <- time_subset$w_AC
      newdata[, (intervene_cols) := intervention]
    } else {
      weights <- time_subset$w_C
    }
    time_subset[, Q1 := predict(model, newdata = newdata, type = "response")]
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

estimate_g <- function(data, baseline_covs, A_covs, C_covs, max_time, n_lags = NULL) {
  # Treatment model: P(A_k = 1 | k, Abar, Lbar)
  A_lags <- paste0("lag", 1:(max_time - 1), "_A")
  A_form <- outcome_form("time", "A", baseline_covs, A_covs, max_time, n_lags = n_lags)
  A_form <- update(A_form, reformulate(c(".", A_lags)))
  A_model <- glm(A_form, data = data, family = binomial())
  data[, prob_A := predict(A_model, newdata = data, type = "response")]

  # Censoring model: P(C_k = 1 | k, Abar, Lbar)
  C_form <- outcome_form("time", "C", baseline_covs, C_covs, max_time, iter = 0, n_lags = n_lags)
  C_model <- glm(C_form, data = data, family = binomial())
  data[, prob_C := predict(C_model, newdata = data, type = "response")]

  # Truncation threshold
  data[, threshold := sqrt(.N) * log(.N / 5), by = time]

  # ## Compute stabilised weights
  # # Marginal treatment model for stabilization: P(A_k = 1 | Abar_{k-1}, k)
  # A_marg_form <- reformulate(c("time", "I(time^2)", "I(time^3)", A_lags), response = "A")
  # A_marg_model <- glm(A_marg_form, data = data, family = binomial())
  # data[, prob_A_marg := predict(A_marg_model, newdata = data, type = "response")]

  # # Marginal censoring model for stabilization: P(C_k = 1 | Abar_k, k)
  # C_marg_form <- reformulate(c("time", "I(time^2)", "I(time^3)", "A", A_lags), response = "C")
  # C_marg_model <- glm(C_marg_form, data = data, family = binomial())
  # data[, prob_C_marg := predict(C_marg_model, newdata = data, type = "response")]

  # # Stabilized censoring-only weights (for natural course)
  # data[, w_C := cumprod(prob_C_marg / prob_C), by = id]
  # data[, w_C := pmin(w_C, threshold)]

  # # Stabilized treatment + censoring weights (for always treat)
  # data[, w_A := cumprod(prob_A_marg / prob_A), by = id]
  # data[, w_A := pmin(w_A, threshold)]
  # data[, w_AC := pmin(w_A * w_C, threshold)]

  data[, w_C := pmin(cumprod(C / prob_C), threshold), by = id]
  data[, w_AC := pmin(cumprod((C * A) / (prob_C * prob_A)), threshold), by = id]

  list(data = data, model = C_model)
}
