run_ipw <- function(
  data,
  bl_covs,
  covs,
  exposure,
  final_time = 9,
  verbose = TRUE
) {
  models <- list()

  # Estimate weights
  trt_models <- estimate_weights(data, bl_covs, covs, final_time)
  models <- trt_models$models
  data <- trt_models$data

  if (verbose) {
    print(lapply(models, summary))
  }

  # Cumulative weights over time
  data <- cumulative_weights(data)

  # Estimate cumulative incidence
  risk <- estimate_cumulative_incidence(data, exposure)

  risk
}

estimate_weights <- function(data, bl_covs, covs, final_time) {
  models <- list()

  ## Treatment
  # Denominator formula: P(A_k | k, Abar, Lbar)
  denom_form <- treatment_form(
    "A",
    bl_covs,
    covs,
    final_time,
    lag_time = 1,
    type = "denom"
  )
  denom_model <- glm(denom_form, data = data, family = binomial())
  models$trt_denom <- denom_model
  pred_prob <- predict(denom_model, newdata = data, type = "response")
  data[, ipw_trt_denom := ifelse(A == 1, pred_prob, 1 - pred_prob)]

  # Numerator: P(A_k | k, Abar)
  numer_form <- treatment_form(
    "A",
    bl_covs,
    covs,
    9,
    lag_time = 1,
    type = "numer"
  )
  numer_model <- glm(numer_form, data = data, family = binomial())
  models$trt_numer <- numer_model
  pred_prob <- predict(numer_model, newdata = data, type = "response")
  data[, ipw_trt_numer := ifelse(A == 1, pred_prob, 1 - pred_prob)]

  ## Censoring
  # Denominator formula: P(C_k | k, Abar, Lbar)
  denom_form <- treatment_form(
    "C",
    bl_covs,
    covs,
    9,
    lag_time = 0,
    type = "denom"
  )
  denom_model <- glm(denom_form, data = data, family = binomial())
  models$cens_denom <- denom_model
  pred_prob <- predict(denom_model, newdata = data, type = "response")
  data[, ipw_cens_denom := 1 - pred_prob]

  # Numerator: P(C_k | k, Abar)
  numer_form <- treatment_form(
    "C",
    bl_covs,
    covs,
    9,
    lag_time = 0,
    type = "numer"
  )
  numer_model <- glm(numer_form, data = data, family = binomial())
  models$cens_numer <- numer_model
  pred_prob <- predict(numer_model, newdata = data, type = "response")
  data[, ipw_cens_numer := 1 - pred_prob]

  list(data = data, models = models)
}

# Calculate cumulative weights over time for each individual
cumulative_weights <- function(data) {
  setorder(data, id, time)

  data[, ipw_trt := ipw_trt_numer / ipw_trt_denom]
  data[, ipw_cens := ipw_cens_numer / ipw_cens_denom]
  data[, ipw := ipw_trt * ipw_cens]

  # Cumulative product of weights over time
  data[, cum_ipw := cumprod(ipw), by = id]

  # Truncate extreme weights at 1st and 99th percentiles
  lower <- quantile(data$cum_ipw, 0.01, na.rm = TRUE)
  upper <- quantile(data$cum_ipw, 0.99, na.rm = TRUE)
  data[, cum_ipw_trunc := pmin(pmax(cum_ipw, lower), upper)]

  data
}

# Estimate total effect risk using weighted product limit
estimate_cumulative_incidence <- function(data, exposure) {
  data <- data[,
    list(
      haz_1 = sum(Y * (1 - lag1_Y) * cum_ipw_trunc * A, na.rm = TRUE) /
        sum((1 - lag1_Y) * cum_ipw_trunc * A, na.rm = TRUE),
      haz_0 = sum(Y * (1 - lag1_Y) * cum_ipw_trunc, na.rm = TRUE) /
        sum((1 - lag1_Y) * cum_ipw_trunc, na.rm = TRUE)
    ),
    by = time
  ]

  # Hazards to cumulative incidence
  setorder(data, time)
  data[, risk1 := cumsum(haz_1 * cumprod(1 - shift(haz_1, fill = 0)))]
  data[, risk0 := cumsum(haz_0 * cumprod(1 - shift(haz_0, fill = 0)))]

  # Reshape to match ice output
  risk <- melt(
    data[, .(time, risk0, risk1)],
    id.vars = "time",
    variable.name = "strategy",
    value.name = "risk"
  )
  risk[, strategy := gsub("risk", "", strategy)]
  risk[, exposure := exposure]

  risk
}
