tmle <- function(
  data,
  baseline_covs,
  time_varying_covs,
  num_lags = NULL,
  strategy,
  learners
) {
  # arguments
  trt_vars <- grep("A_", names(data), value = TRUE)
  outcome_vars <- grep("Y_", names(data), value = TRUE)
  cens_vars <- grep("C_", names(data), value = TRUE)
  compete_vars <- grep("D_", names(data), value = TRUE)
  times <- as.integer(sub("Y_", "", outcome_vars))
  time_vary <- lapply(times, \(k) paste0(time_varying_covs, "_", k))
  if (is.null(strategy)) {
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
  lmtp_out <- lmtp_survival(
    data,
    trt = trt_vars,
    outcome = outcome_vars,
    baseline = baseline_covs,
    time_vary = time_vary,
    cens = cens_vars,
    compete = compete_vars,
    shift = intervention,
    learners_outcome = learners,
    learners_trt = learners,
    estimator = "lmtp_tmle",
    mtp = FALSE,
    k = k,
    folds = 1,
    control = lmtp_control(.discrete = FALSE, .trim = 0.99)
  )

  lapply(lmtp_out, \(x) print(x$fits_m))
  lapply(lmtp_out, \(x) print(x$fits_r))

  method <- if (length(learners) == 1) {
    "tmle_glm"
  } else {
    "tmle_SL"
  }

  data.table(
    method = method,
    time = tidy(lmtp_out)$time,
    estimand = ifelse(is.null(strategy), "EY0", "EY1"),
    estimate = 1 - tidy(lmtp_out)$estimate,
    conf_low = 1 - tidy(lmtp_out)$conf.high,
    conf_high = 1 - tidy(lmtp_out)$conf.low
  )
}
