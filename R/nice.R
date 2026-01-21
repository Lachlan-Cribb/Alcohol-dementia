nice <- function(
  data,
  exposure,
  cens,
  compete,
  outcome,
  baseline_covs,
  time_varying_covs,
  covtypes,
  at_risk_conditional = TRUE,
  skip_AV2 = TRUE,
  total_effect = TRUE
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
    skip_AV2 = skip_AV2
  )

  max_time <- max(data$time)

  # start time at zero
  data[, time := time - 1]

  # models
  time_varying_covs <- c(time_varying_covs, "A")
  covmodels <- covariate_form("time", baseline_covs, time_varying_covs, max_time)
  ymodel <- outcome_form("time", "Y", baseline_covs, time_varying_covs, max_time)
  dmodel <- outcome_form("time", "D", baseline_covs, time_varying_covs, max_time)
  cmodel <- outcome_form("time", "C", baseline_covs, time_varying_covs, max_time)

  # covariate arguments
  covparams <- list(covmodels = covmodels)
  covtypes <- c(covtypes, "binary") # A is binary (at end to match covnames)

  # other args
  if (total_effect) {
    compevent_cens <- TRUE
  } else {
    compevent_cens <- FALSE
  }
  if (nrow(data) > 20000) {
    nsimul <- nrow(data)
  } else {
    nsimul <- 20000
  }

  # estimate

  estimates <- gformula(
    data,
    id = "id",
    time_name = "time",
    time_points = max_time,
    covnames = time_varying_covs,
    covtypes = covtypes,
    covparams = covparams,
    histvars = list(time_varying_covs),
    histories = c(lagged),
    basecovs = baseline_covs,
    outcome_name = "Y",
    outcome_type = "survival",
    ymodel = ymodel,
    compevent_name = "D",
    compevent_model = dmodel,
    compevent_cens = !total_effect,
    censor_name = "C",
    censor_model = cmodel,
    ref_int = 0,
    nsimul = nsimul,
    nsamples = 0,
    intervention1.A = list(static, rep(1, max_time)),
    seed = 1234
  )

  # return tidy results
  data.table(
    time = estimates$result$k + 1,
    A = as.character(estimates$result$`Interv.`),
    risk = estimates$result$`g-form risk`
  )
}
