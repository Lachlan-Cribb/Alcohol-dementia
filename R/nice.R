nice <- function(
  data,
  baseline_covs,
  time_varying_covs,
  covtypes,
  skip_AV2 = TRUE,
  shift_events_forward_one = TRUE,
  num_lags = NULL
) {
  # dataset to long (person period) format
  data <- wide_to_long(
    data = data,
    baseline_covs = baseline_covs,
    time_varying_covs = time_varying_covs,
    at_risk_conditional = TRUE,
    skip_AV2 = skip_AV2,
    shift_events_forward_one = shift_events_forward_one
  )

  if (skip_AV2) {
    data[, time := ifelse(time > 1, time - 1, time)]
  }
  # start time at 0
  data[, time := time - 1]

  max_time <- length(unique(data$time))

  # models
  all_time_varying_covs <- c(time_varying_covs, "A")
  if (!is.null(num_lags)) {
    names(num_lags) <- time_varying_covs
  }
  covmodels <- covariate_form(
    "time",
    baseline_covs,
    all_time_varying_covs,
    max_time,
    n_lags = num_lags
  )
  ymodel <- outcome_form(
    "time",
    "Y",
    baseline_covs,
    all_time_varying_covs,
    max_time,
    n_lags = num_lags
  )
  dmodel <- outcome_form(
    "time",
    "D",
    baseline_covs,
    all_time_varying_covs,
    max_time,
    n_lags = num_lags
  )
  cmodel <- outcome_form(
    "time",
    "C",
    baseline_covs,
    all_time_varying_covs,
    max_time,
    n_lags = num_lags
  )

  # covariate arguments
  covparams <- list(covmodels = covmodels)
  all_covtypes <- c(covtypes, "binary") # A is binary (at end to match covnames)

  # other args
  unique_ids <- length(unique(data$id))
  if (unique_ids > 20000) {
    nsimul <- unique_ids
  } else {
    nsimul <- 20000
  }

  # estimate
  gformula_args <- list(
    obs_data = data,
    id = "id",
    time_name = "time",
    time_points = max_time,
    covnames = all_time_varying_covs,
    covtypes = all_covtypes,
    covparams = covparams,
    histvars = list(all_time_varying_covs),
    histories = c(lagged),
    basecovs = baseline_covs,
    outcome_name = "Y",
    outcome_type = "survival",
    ymodel = ymodel,
    compevent_name = "D",
    compevent_model = dmodel,
    compevent_cens = FALSE,
    censor_name = "C",
    censor_model = cmodel,
    ref_int = 0,
    nsimul = nsimul,
    nsamples = 0,
    intervention1.A = list(static, rep(1, max_time)),
    seed = 1234,
    model_fits = FALSE
  )
  estimates <- do.call(gformula, gformula_args)

  # return tidy results
  dt <- data.table(
    time = estimates$result$k + 1,
    interv = estimates$result$`Interv.`,
    risk = estimates$result$`g-form risk`
  )
  result <- dcast(dt, time ~ interv, value.var = "risk")
  setnames(result, c("time", "EYA", "EY1"))
  result[, RR := EY1 / EYA]
  result <- melt(result, id.vars = "time", variable.name = "estimand", value.name = "estimate")
  result[, method := "nice"]
  setorder(result, time)
  result[, .(method, time, estimand, estimate)]
}
