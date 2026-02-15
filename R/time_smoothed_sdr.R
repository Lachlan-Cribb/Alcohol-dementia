smoothed_sdr <- function(
  data,
  baseline_covs,
  time_varying_covs,
  num_lags = NULL,
  strategy
) {
  # arguments
  trt_vars <- grep("A_", names(data), value = TRUE)
  outcome_vars <- grep("Y_", names(data), value = TRUE)
  cens_vars <- grep("C_", names(data), value = TRUE)
  compete_vars <- grep("D_", names(data), value = TRUE)
  times <- as.integer(sub("Y_", "", outcome_vars))
  time_vary <- lapply(times, \(k) paste0(time_varying_covs, "_", k))
  if (strategy == "natural") {
    intervention <- NULL
  } else {
    intervention <- static_binary_on
  }
  if (is.null(num_lags)) {
    k <- Inf
  } else {
    k <- num_lags
  }

  # reverse censoring (C = 1 is uncensored)
  data[, (cens_vars) := lapply(.SD, \(x) 1 - x), .SDcols = cens_vars]

  data <- as.data.frame(data)

  # LMTP
  lmtp_out <- lmtp_curve(
    data,
    trt = trt_vars,
    outcome = outcome_vars,
    baseline = baseline_covs,
    time_vary = time_vary,
    cens = cens_vars,
    compete = compete_vars,
    shift = intervention,
    outcome_type = "survival",
    mtp = FALSE,
    k = k,
    learners_outcome = "glm",
    learners_trt = "glm",
    folds = 10
  )

  data.table(
    time = tidy(lmtp_out)$time,
    risk = 1 - tidy(lmtp_out)$estimate,
    A = ifelse(strategy == "natural", 0, 1)
  )
}
