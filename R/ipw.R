get_ipw_natural_course <- function(
  data,
  bl_covs,
  covs,
  final_time = 10
) {
  data <- data[time <= final_time]
  total_time_points <- length(unique(data$time))
  # Remove rows after outcome or censoring occur (subjects are kept in risk set
  # after competing event)
  data[, any_event := cumsum(pmax(Y, D, C, na.rm = TRUE)), by = id]
  data <- data[is.na(any_event) | any_event < 2, ]
  data[, any_event := NULL]

  # reverse censoring and outcome (for consistency with ice approach)
  data[, `:=`(C = 1 - C, Y = 1 - Y)]

  # create indicator for being at risk
  data[, N := ifelse(shift(Y, fill = 1) == 1 & shift(D, fill = 0) == 0, 1, 0)]

  # add lags to data
  data <- create_lags(data, covs)

  # Remove rows from observations at risk and with missing trt or cov data
  covs <- c("A", covs)
  observed <- data$lag1_C == 1
  at_risk <- data$N == 1
  to_remove <- (observed & at_risk) & !complete.cases(data[, ..covs])
  data <- data[!to_remove]

  # Estimate weights
  weights <- estimate_weights(data, bl_covs, covs, total_time_points)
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

estimate_weights <- function(data, bl_covs, covs, total_time_points) {
  # Denominator formula: P(C_k | k, Abar, Lbar)
  C_form <- treatment_form("C", bl_covs, covs, total_time_points, lag_time = 0)
  C_model <- glm(C_form, data = data[lag1_D == 0, ], family = binomial())
  data[, prob_C := predict(C_model, newdata = data, type = "response")]

  # Compute weights
  setorder(data, id, time)
  data[, numer := cumprod(C), by = id]
  data[, denom := cumprod(prob_C), by = id]
  data[, ipw := numer / denom]

  list(data = data, model = C_model)
}
