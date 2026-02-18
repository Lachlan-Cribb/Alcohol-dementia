ipw <- function(
  data,
  baseline_covs,
  time_varying_covs,
  skip_AV2 = TRUE,
  shift_events_forward_one = TRUE,
  num_lags = NULL
) {
  # dataset to long (person period) format
  data <- wide_to_long(
    data = data,
    baseline_covs = baseline_covs,
    time_varying_covs = time_varying_covs,
    at_risk_conditional = TRUE,
    skip_AV2 = skip_AV2,
    shift_events_forward_one = shift_events_forward_one
  )
  max_time <- length(unique(data$time))

  # reverse censoring and outcome (for consistency with ice approach)
  data[, `:=`(C = 1 - C, Y = 1 - Y)]

  # add lags to data
  data <- create_lags(data, c(time_varying_covs, c("A", "D")), fill = 0)
  data <- create_lags(data, c("C", "Y"), fill = 1)

  # Estimate weights
  if (!is.null(num_lags)) {
    names(num_lags) <- time_varying_covs
  }
  C_covs <- c(time_varying_covs, "A")
  weights <- estimate_weights(
    data,
    baseline_covs,
    time_varying_covs,
    C_covs,
    max_time,
    n_lags = num_lags
  )
  data <- weights$data

  # Spline params for pooled logistic model
  setorder(data, id, time)
  data[, cumsum_A := cumsum(A), by = id]
  time_knots <- quantile(data$time, c(0.1, 0.5, 0.9))
  A_knots <- quantile(data$cumsum_A, c(0.1, 0.5, 0.9))

  # Natural course: estimate hazards for event and death with weighted pooled logistic model
  msm_Y_0 <- glm(
    (1 - Y) ~ rcs(time, time_knots),
    data = data,
    weights = w_C,
    family = quasibinomial()
  )
  msm_D_0 <- glm(
    D ~ rcs(time, time_knots),
    data = data,
    weights = w_C,
    family = quasibinomial()
  )

  # compute natural course risk from estimated hazards
  newdata_0 <- data.table(time = seq_len(max_time))
  result <- data.table(
    time = seq_len(max_time),
    h1_0 = predict(msm_Y_0, newdata = newdata_0, type = "response"),
    h2_0 = predict(msm_D_0, newdata = newdata_0, type = "response")
  )
  result[,
    risk_0 := cumsum(
      h1_0 * (1 - h2_0) * cumprod((1 - shift(h1_0, fill = 0)) * (1 - shift(h2_0, fill = 0)))
    )
  ]

  # Always treat: fit weighted pooled logistic model for event and death
  msm_Y <- glm(
    (1 - Y) ~ rcs(time, time_knots) * rcs(cumsum_A, A_knots),
    data = data,
    weights = w_AC,
    family = quasibinomial()
  )
  msm_D <- glm(
    D ~ rcs(time, time_knots) * rcs(cumsum_A, A_knots),
    data = data,
    weights = w_AC,
    family = quasibinomial()
  )

  # Predict hazards under always-treat (cumsum_A = time)
  newdata <- data.table(
    time = seq_len(max_time),
    cumsum_A = seq_len(max_time)
  )
  result[, h1_1 := predict(msm_Y, newdata = newdata, type = "response")]
  result[, h2_1 := predict(msm_D, newdata = newdata, type = "response")]

  # Compute risk under always treat
  result[,
    risk_1 := cumsum(
      h1_1 *
        (1 - h2_1) *
        cumprod((1 - shift(h1_1, fill = 0)) * (1 - shift(h2_1, fill = 0)))
    )
  ]

  result[, RR := risk_1 / risk_0]
  result <- melt(
    result[, .(time, EYA = risk_0, EY1 = risk_1, RR)],
    id.vars = "time",
    variable.name = "estimand",
    value.name = "estimate"
  )
  result[, method := "ipw"]
  setorder(result, time)
  result[, .(method, time, estimand, estimate)]
}

estimate_weights <- function(
  data,
  baseline_covs,
  A_covs,
  C_covs,
  max_time,
  n_lags = NULL,
  truncate_threshold = 0.025
) {
  # Treatment model: P(A_k = 1 | k, Abar, Lbar)
  A_lags <- paste0("lag", 1:(max_time - 1), "_A")
  A_form <- outcome_form("time", "A", baseline_covs, A_covs, max_time, n_lags = n_lags)
  A_form <- update(A_form, reformulate(c(".", A_lags)))
  A_model <- glm(A_form, data = data, family = binomial())
  data[, prob_A := predict(A_model, newdata = data, type = "response")]
  data[, dens_A := ifelse(A == 1, prob_A, 1 - prob_A)]

  # Censoring model: P(C_k = 1 | k, Abar, Lbar)
  C_form <- outcome_form("time", "C", baseline_covs, C_covs, max_time, iter = 0, n_lags = n_lags)
  C_model <- glm(C_form, data = data, family = binomial())
  data[, prob_C := predict(C_model, newdata = data, type = "response")]

  # Truncation threshold
  data[,
    threshold := sqrt(sum(C == 1, na.rm = TRUE)) * log(sum(C == 1, na.rm = TRUE) / 5),
    by = time
  ]

  ## Compute stabilised weights
  # Marginal treatment model for stabilization: P(A_k = 1 | Abar_{k-1}, k)
  A_marg_form <- reformulate(c("time", "I(time^2)", "I(time^3)", A_lags), response = "A")
  A_marg_model <- glm(A_marg_form, data = data, family = binomial())
  data[, prob_A_marg := predict(A_marg_model, newdata = data, type = "response")]
  data[, dens_A_marg := ifelse(A == 1, prob_A_marg, 1 - prob_A_marg)]

  # Marginal censoring model for stabilization: P(C_k = 1 | Abar_k, k)
  C_marg_form <- reformulate(c("time", "I(time^2)", "I(time^3)", "A", A_lags), response = "C")
  C_marg_model <- glm(C_marg_form, data = data, family = binomial())
  data[, prob_C_marg := predict(C_marg_model, newdata = data, type = "response")]

  # Stabilized censoring-only weights (for natural course)
  data[, w_C := cumprod(prob_C_marg / prob_C), by = id]
  data[, w_C := pmin(w_C, 1 / truncate_threshold)]

  # Stabilized treatment + censoring weights (for always treat)
  data[, w_A := cumprod(dens_A_marg / dens_A), by = id]
  data[, w_AC := pmin(w_A * w_C, 1 / truncate_threshold)]

  list(data = data, model = C_model)
}
