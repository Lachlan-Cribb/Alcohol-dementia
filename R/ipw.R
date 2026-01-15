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

  # reverse censoring and outcome (for consistency with lmtp approach)
  data[, `:=`(C = 1 - C, Y = 1 - Y)]

  # create indicator for being at risk
  data[, N := ifelse(shift(Y, fill = 1) == 1 & shift(D, fill = 0) == 0, 1, 0)]

  # add lags to data
  data <- create_lags(data, covs)

  # Remove rows from obs at risk and with missing trt or cov data
  covs <- c("A", covs)
  observed <- data$lag1_C == 1
  at_risk <- data$N == 1
  to_remove <- (observed & at_risk) & !complete.cases(data[, ..covs])
  data <- data[!to_remove]

  # Estimate weights
  weights <- estimate_weights(data, bl_covs, covs, total_time_points)
  data <- weights$data

  # weighted Aalen-Johansen
  setorder(data, id, time)
  surv_data <- data[, .SD[.N], by = id]
  surv_data[, event := as.factor(fcase(Y == 0, 1L, D == 1, 2L, default = 0L))]
  out <- survfit(Surv(time, event) ~ 1, data = surv_data, weights = ipw)

  # output
  result <- data.table(time = out$time, risk = out$pstate[, 2])
  result[, list(time, risk)]
}

estimate_weights <- function(data, bl_covs, covs, total_time_points) {
  # Denominator formula: P(C_k | k, Abar, Lbar)
  C_form <- treatment_form("C", bl_covs, covs, total_time_points, lag_time = 0)
  C_model <- glm(C_form, data = data[lag1_D == 0, ], family = binomial())
  data[, prob_C := predict(C_model, newdata = data, type = "response")]

  # Compute weights
  setorder(data, id, time)
  data[, numer := cumprod(C), by = id]
  data[, denom := cumprod(shift(prob_C, 1, fill = 1)), by = id]
  data[, ipw := numer / denom]

  list(data = data, model = C_model)
}
