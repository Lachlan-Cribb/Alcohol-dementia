sdr <- function(
  data,
  exposure,
  cens,
  compete,
  outcome,
  baseline_covs,
  time_varying_covs,
  strategy,
  at_risk_conditional = FALSE,
  skip_AV2 = TRUE,
  learners,
  shift_events_forward_one = TRUE
) {
  # dataset to long (person period) format
  data <- wide_to_long(
    data = data,
    exposure = exposure,
    cens = cens,
    compete = compete,
    outcome = outcome,
    baseline_covs = baseline_covs,
    time_varying_covs = time_varying_covs,
    at_risk_conditional = at_risk_conditional,
    skip_AV2 = skip_AV2,
    shift_events_forward_one = shift_events_forward_one
  )
  # start time at 1
  data[, time := time + 1]
  max_time <- length(unique(data$time))
  # For total effect, set outcome to 0 if death has occurred
  data[, Y := fifelse(D == 1 & !is.na(D), 0, Y)]

  # reverse censoring (C = 1 is uncensored)
  data[, C := 1 - C]

  # standardise continuous covariates (for superlearner algorithms)
  all_covs <- c(baseline_covs, time_varying_covs)
  data[, (all_covs) := lapply(.SD, my_scale), .SDcols = all_covs]

  # back to wide format
  tv_vars <- c("A", "Y", "C", "D", time_varying_covs)
  id_formula <- paste(c("id", baseline_covs), collapse = " + ")
  data <- dcast(
    data,
    as.formula(paste(id_formula, "~ time")),
    value.var = tv_vars,
    sep = "_"
  )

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
    learners_outcome = c("glm", "glmnet"),
    learners_trt = c("glm", "glmnet"),
    k = 2,
    mtp = FALSE,
    folds = 2,
    control = lmtp_control(.trim = 0.975)
  )

  return(lmtp_out)

  data.table(
    time = tidy(lmtp_out)$time,
    risk = 1 - tidy(lmtp_out)$estimate,
    A = ifelse(strategy == "natural", 0, 1)
  )
}
