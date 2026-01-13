get_ipw_natural_course <- function(
  data,
  bl_covs,
  covs,
  final_time = 10
) {
  # Remove rows after outcome, censoring, or competing event occurs
  data[, any_event := cumsum(pmax(Y, C, D, na.rm = TRUE)), by = id]
  data <- data[
    any_event == 0 | (any_event == 1 & (Y == 1 | C == 1 | D == 1)),
  ]
  data[, any_event := NULL]

  # Estimate weights
  weights <- estimate_weights(data, bl_covs, covs, final_time)
  data <- weights$data

  # Estimate total effect risk using weighted product limit
  data <- data[,
    list(
      haz = sum(Y * (1 - lag1_Y) * ipw, na.rm = TRUE) /
        sum((1 - lag1_Y) * ipw, na.rm = TRUE)
    ),
    by = time
  ]

  # Hazards to cumulative incidence
  setorder(data, time)
  data[, risk := cumsum(haz * cumprod(1 - shift(haz, fill = 0)))]
  data[, .(time, risk)]
}

estimate_weights <- function(data, bl_covs, covs, final_time) {
  # Denominator formula: P(C_k | k, Abar, Lbar)
  C_form <- treatment_form("C", bl_covs, covs, 9, lag_time = 0)
  C_model <- glm(C_form, data = data, family = binomial())
  prob_C <- predict(C_model, newdata = data, type = "response")
  data[, ipw := 1 - prob_C]

  # Compute weights
  setorder(data, id, time)
  data[, numer := cumprod(1 - C), by = id]
  data[, denom := cumprod(ipw), by = id]
  data[, ipw := numer / denom]

  list(data = data, model = C_model)
}
