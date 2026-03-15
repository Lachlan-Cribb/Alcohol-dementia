tmle_targets <- list(
  # impute missing covariates and intermittently missing cognitive outcomes
  tar_rep(
    df_imp,
    impute(
      data = df,
      exposures = exposures,
      bl_covs = baseline_covariates,
      covs = time_varying_covariates,
      m = 1,
      iter = 10,
      method = "cart"
    ),
    batches = 10,
    reps = 1
  ),
  # add annual outcome indicators
  tar_target(df_outcomes, add_outcome_indicators(df_imp), pattern = map(df_imp)),
  # remove participants with prevalent events at baseline
  tar_target(
    df_risk,
    df_outcomes[AV1_Death == 0 & AV1_Dementia == 0 & AV1_Cind == 0 & AV1_Cind_Cens == 0, ],
    pattern = map(df_outcomes)
  ),
  # time smoothed TMLE
  tar_target(
    smoothed_tmle_estimates,
    smoothed_tmle(
      df_risk,
      exposure = exposure_vars,
      cens = "Cind_Cens",
      compete = "Cind_Compete",
      outcome = "Cind",
      id_col = "shared_monash_id",
      baseline_covs = baseline_covariates,
      time_varying_covs = time_varying_covariates,
      num_lags = c(1, 1, 8, 1, 1, 8, 8, 8, 8, 8, 8, 8, 8, 8),
      skip_AV2 = TRUE,
      shift_events_forward_one = TRUE
    ),
    pattern = cross(df_risk, exposure_vars)
  ),
  # time smoothed TMLE with superlearning
  tar_target(
    smoothed_tmle_SL_estimates,
    smoothed_tmle(
      df_risk,
      exposure = exposure_vars,
      cens = "Cind_Cens",
      compete = "Cind_Compete",
      outcome = "Cind",
      id_col = "shared_monash_id",
      baseline_covs = baseline_covariates,
      time_varying_covs = time_varying_covariates,
      num_lags = c(1, 1, 8, 1, 1, 8, 8, 8, 8, 8, 8, 8, 8, 8),
      skip_AV2 = TRUE,
      shift_events_forward_one = TRUE,
      superlearner = TRUE,
      learners = learners
    ),
    pattern = cross(df_risk, exposure_vars)
  ),
  # combine across MI
  tar_target(smoothed_tmle_summary, pool_rubin(smoothed_tmle_estimates)),
  tar_target(smoothed_tmle_SL_summary, pool_rubin(smoothed_tmle_SL_estimates)),

  ## DEATH OUTCOME ##

  tar_target(
    smoothed_tmle_estimates_death,
    smoothed_tmle(
      df_risk,
      exposure = exposure_vars,
      cens = "Death_Cens",
      compete = "Death_Compete",
      outcome = "Death",
      id_col = "shared_monash_id",
      has_competing_events = FALSE,
      baseline_covs = baseline_covariates,
      time_varying_covs = time_varying_covariates,
      num_lags = c(1, 1, 8, 1, 1, 8, 8, 8, 8, 8, 8, 8, 8, 8),
      skip_AV2 = TRUE,
      shift_events_forward_one = TRUE
    ),
    pattern = cross(df_risk, exposure_vars)
  ),
  # time smoothed TMLE with superlearning
  tar_target(
    smoothed_tmle_SL_estimates_death,
    smoothed_tmle(
      df_risk,
      exposure = exposure_vars,
      cens = "Death_Cens",
      compete = "Death_Compete",
      outcome = "Death",
      id_col = "shared_monash_id",
      has_competing_events = FALSE,
      baseline_covs = baseline_covariates,
      time_varying_covs = time_varying_covariates,
      num_lags = c(1, 1, 8, 1, 1, 8, 8, 8, 8, 8, 8, 8, 8, 8),
      skip_AV2 = TRUE,
      shift_events_forward_one = TRUE,
      superlearner = TRUE,
      learners = learners
    ),
    pattern = cross(df_risk, exposure_vars)
  ),
  # combine across MI
  tar_target(smoothed_tmle_summary_death, pool_rubin(smoothed_tmle_estimates_death)),
  tar_target(smoothed_tmle_SL_summary_death, pool_rubin(smoothed_tmle_SL_estimates_death))
)
