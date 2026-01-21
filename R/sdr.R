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
  learners
) {
  # data to long format
  data <- wide_to_long(
    data = data,
    exposure = exposure,
    cens = cens,
    compete = compete,
    outcome = outcome,
    baseline_covs = baseline_covs,
    time_varying_covs = time_varying_covs,
    at_risk_conditional = at_risk_conditional,
    skip_AV2 = skip_AV2
  )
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
    value.var = tv_vars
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
  lmtp_survival(
    data,
    trt = trt_vars,
    outcome = outcome_vars,
    baseline = baseline_covs,
    time_vary = time_vary,
    cens = cens_vars,
    compete = compete_vars,
    estimator = "lmtp_sdr",
    shift = intervention,
    k = Inf,
    mtp = FALSE,
    id = "id",
    learners_outcome = learners,
    learners_trt = learners,
    folds = 1,
    control = lmtp_control(.trim = 0.975)
  )
}
