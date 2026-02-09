sdr <- function(
  data,
  baseline_covs,
  time_varying_covs,
  strategy,
  skip_AV2 = TRUE,
  shift_events_forward_one = TRUE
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
    estimator = "lmtp_sdr",
    shift = intervention,
    mtp = FALSE,
    learners_outcome = c("SL.glm", "SL.glmnet", "SL.mean"),
    learners_trt = c("SL.glm", "SL.glmnet", "SL.mean"),
    control = lmtp_control(.discrete = FALSE)
  )

  data.table(
    time = tidy(lmtp_out)$time,
    risk = 1 - tidy(lmtp_out)$estimate,
    A = ifelse(strategy == "natural", 0, 1)
  )
}
