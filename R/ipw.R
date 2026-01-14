get_ipw_natural_course <- function(
  data,
  bl_covs,
  covs
) {
  # Remove rows after outcome or censoring occur (subjects are kept in risk set
  # after competing event)
  data[, any_event := cumsum(pmax(Y, C, na.rm = TRUE)), by = id]
  data <- data[is.na(any_event) | any_event < 2, ]
  data[, any_event := NULL]

  # Set outcome to 0 if death has occurred
  data[, Y := fifelse(D == 1 & !is.na(D), 0, Y)]

  # Create lags
  data <- create_lags(data, covs)

  # set C = 0 after death occurs
  data[, C := fifelse(lag1_D == 1 & !is.na(lag1_D), 0, C)]

  # Estimate weights
  weights <- estimate_weights(data, bl_covs, covs)
  data <- weights$data

  # Estimate total effect risk using weighted product limit
  setorder(data, time)
  data <- data[,
    list(
      haz = sum(Y * (1 - lag1_Y) * ipw, na.rm = TRUE) /
        sum((1 - lag1_Y) * ipw, na.rm = TRUE)
    ),
    by = time
  ]
  data[, risk := cumsum(haz * cumprod(1 - shift(haz, fill = 0)))]
  data[, .(time, risk)]
}

estimate_weights <- function(data, bl_covs, covs) {
  # Denominator formula: P(C_k | k, Abar, Lbar)
  C_form <- treatment_form("C", bl_covs, covs, 9, lag_time = 0)
  C_model <- glm(C_form, data = data[lag1_D == 0, ], family = binomial())
  data[, prob_C := predict(C_model, newdata = data, type = "response")]
  # probability of censoring is deterministically 0 after competing event
  data[, prob_C := fifelse(lag1_D == 1 & !is.na(lag1_D), 0, prob_C)]

  # Compute weights
  setorder(data, id, time)
  data[, numer := cumprod(1 - C), by = id]
  data[, denom := cumprod(1 - prob_C), by = id]
  data[, ipw := numer / denom]

  list(data = data, model = C_model)
}
