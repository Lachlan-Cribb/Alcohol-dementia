tmle <- function(
  data,
  baseline_covs,
  time_varying_covs,
  exposure = NULL,
  cens = NULL,
  compete = NULL,
  outcome = NULL,
  id_col = "id",
  learners = "SL.glm",
  folds = 10,
  trim = 0.95,
  discrete = FALSE
) {
  # If outcome parameters provided, prepare data; otherwise assume already prepared
  if (!is.null(outcome)) {
    data <- prepare_for_est(
      data,
      exposure = exposure,
      cens = cens,
      compete = compete,
      outcome = outcome,
      baseline_covs = baseline_covs,
      time_varying_covs = time_varying_covs,
      id_col = id_col
    )
  }

  # remove AV2 for exposure and AV1 for outcomes
  data <- data[, !c("A_2", "C_1", "D_1", "Y_1")]

  # arguments - use anchored patterns to avoid matching CVD_* as D_*
  trt_vars <- grep("^A_[0-9]+$", names(data), value = TRUE)
  outcome_vars <- grep("^Y_[0-9]+$", names(data), value = TRUE)
  cens_vars <- grep("^C_[0-9]+$", names(data), value = TRUE)
  compete_vars <- grep("^D_[0-9]+$", names(data), value = TRUE)
  times <- c(1, 3:10)
  time_vary <- lapply(times, \(k) paste0(time_varying_covs, "_", k))

  # reverse censoring (C = 1 is uncensored)
  data[, (cens_vars) := lapply(.SD, \(x) 1 - x), .SDcols = cens_vars]

  data <- as.data.frame(data)

  # Helper for LMTP estimation
  run_lmtp <- function(shift) {
    lmtp_survival(
      data,
      trt = trt_vars,
      outcome = outcome_vars,
      baseline = baseline_covs,
      time_vary = time_vary,
      cens = cens_vars,
      compete = compete_vars,
      shift = shift,
      learners_outcome = learners,
      learners_trt = learners,
      estimator = "lmtp_tmle",
      mtp = FALSE,
      folds = folds,
      control = lmtp_control(.discrete = discrete, .trim = trim)
    )
  }

  list(
    reference = run_lmtp(shift = NULL),
    intervention = run_lmtp(shift = static_binary_on)
  )
}
