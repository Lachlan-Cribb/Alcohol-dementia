ipw <- function(
  data,
  exposure,
  cens,
  compete,
  outcome,
  baseline_covs,
  time_varying_covs,
  at_risk_conditional = TRUE,
  skip_AV2 = TRUE,
  total_effect = TRUE
) {
  # data to long format
  data <- wide_to_long(
    data = data,
    exposure = exposure,
    cens = cens,
    compete = compete,
    outcome = outcome,
    baseline_covs = baseline_covs,
    time_varying_covs = time_varying_covs,
    at_risk_conditional = at_risk_conditional,
    skip_AV2 = skip_AV2
  )
  max_time <- length(unique(data$time))

  # reverse censoring and outcome (for consistency with ice approach)
  data[, `:=`(C = 1 - C, Y = 1 - Y)]

  # create indicator for being at risk
  data[, N := ifelse(shift(Y, fill = 1) == 1 & shift(D, fill = 0) == 0, 1, 0)]

  # add lags to data
  data <- create_lags(data, time_varying_covs)

  # Estimate weights
  weights <- estimate_weights(data, baseline_covs, time_varying_covs, max_time)
  data <- weights$data

  # weighted Aalen-Johansen
  setorder(data, time)
  result <- data[,
    list(
      h1 = sum((1 - Y) * N * ipw, na.rm = TRUE) /
        sum(N * ipw, na.rm = TRUE),
      h2 = sum(D * N * ipw, na.rm = TRUE) /
        sum(N * ipw, na.rm = TRUE)
    ),
    by = time
  ]
  result[,
    risk := cumsum(
      h1 *
        (1 - h2) *
        cumprod((1 - shift(h1, fill = 0)) * (1 - shift(h2, fill = 0)))
    )
  ]
  result[, .(time, risk)]
}

estimate_weights <- function(data, baseline_covs, time_varying_covs, max_time) {
  # Denominator formula: P(C_k | k, Abar, Lbar)
  C_form <- outcome_form("time", "C", baseline_covs, time_varying_covs, max_time, lag_time = 0)
  C_model <- glm(C_form, data = data[lag1_D == 0, ], family = binomial())
  data[, prob_C := predict(C_model, newdata = data, type = "response")]

  # Compute weights
  setorder(data, id, time)
  data[, numer := cumprod(C), by = id]
  data[, denom := cumprod(prob_C), by = id]
  data[, ipw := numer / denom]

  list(data = data, model = C_model)
}
