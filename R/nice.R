nice <- function(
  data,
  exposure,
  cens,
  compete,
  outcome,
  baseline_covs,
  time_varying_covs,
  covtypes,
  markov_vars,
  at_risk_conditional = TRUE,
  skip_AV2 = TRUE,
  total_effect = TRUE,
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

  max_time <- max(data$time)

  # models
  all_time_varying_covs <- c(time_varying_covs, "A")
  covmodels <- covariate_form(
    "time",
    baseline_covs,
    all_time_varying_covs,
    max_time,
    markov_vars = markov_vars
  )
  ymodel <- outcome_form(
    "time",
    "Y",
    baseline_covs,
    all_time_varying_covs,
    max_time,
    markov_vars = markov_vars
  )
  dmodel <- outcome_form(
    "time",
    "D",
    baseline_covs,
    all_time_varying_covs,
    max_time,
    markov_vars = markov_vars
  )
  cmodel <- outcome_form(
    "time",
    "C",
    baseline_covs,
    all_time_varying_covs,
    max_time,
    markov_vars = markov_vars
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
    time_points = max_time + 1,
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
    compevent_cens = !total_effect,
    censor_name = "C",
    censor_model = cmodel,
    ref_int = 0,
    nsimul = nsimul,
    nsamples = 0,
    intervention1.A = list(static, rep(1, max_time + 1)),
    seed = 1234,
    model_fits = FALSE
  )
  estimates <- do.call(gformula, gformula_args)

  # return tidy results
  data.table(
    time = estimates$result$k + 1,
    A = as.character(estimates$result$`Interv.`),
    risk = estimates$result$`g-form risk`
  )
}
