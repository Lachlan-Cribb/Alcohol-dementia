ice_targets <- list(
  # bootstrap samples (for ICE)
  tar_rep(
    df_boot,
    {
      boot_df <- df[sample(seq_len(nrow(df)), nrow(df), replace = TRUE)]
      boot_df[, boot_id := seq_len(.N)] # row ID for bootstrap samples
      boot_df
    },
    batches = n_boot_samples
  ),
  # impute missing covariates and intermittently missing cognitive outcomes
  tar_target(
    df_boot_imp,
    impute(
      data = df_boot,
      exposures = exposures,
      bl_covs = baseline_covariates,
      covs = time_varying_covariates,
      m = 2,
      iter = 10,
      method = "cart",
      id_col = "boot_id"
    ),
    pattern = map(df_boot)
  ),
  # add annual outcome indicators
  tar_target(
    df_boot_outcomes,
    lapply(df_boot_imp, add_outcome_indicators, id_col = "boot_id"),
    pattern = map(df_boot_imp)
  ),
  # remove participants with prevalent events at baseline
  tar_target(
    df_boot_risk,
    lapply(df_boot_outcomes, \(x) {
      x[AV1_Death == 0 & AV1_Dementia == 0 & AV1_Cind == 0 & AV1_Cind_Cens == 0, ]
    }),
    pattern = map(df_boot_outcomes)
  ),
  # time smoothed ICE
  tar_target(
    smoothed_ice_estimates_boot,
    lapply(df_boot_risk, \(x) {
      smoothed_ice(
        x,
        exposure = exposure_vars,
        cens = "Cind_Cens",
        compete = "Cind_Compete",
        outcome = "Cind",
        baseline_covs = baseline_covariates,
        time_varying_covs = time_varying_covariates,
        id_col = "boot_id",
        num_lags = c(1, 1, 8, 1, 1, 1, 8, 8, 8, 8, 8, 8, 8, 8),
        skip_AV2 = TRUE,
        shift_events_forward_one = TRUE,
        total_effect = TRUE
      )
    }),
    pattern = cross(df_boot_risk, exposure_vars),
    iteration = "list"
  ),
  tar_target(smoothed_ice_summary, combine_boots(smoothed_ice_estimates_boot)),

  ## DEATH OUTCOME ##

  tar_target(
    smoothed_ice_estimates_boot_death,
    lapply(df_boot_risk, \(x) {
      smoothed_ice(
        x,
        exposure = exposure_vars,
        cens = "Death_Cens",
        compete = "Death_Compete",
        outcome = "Death",
        baseline_covs = baseline_covariates,
        time_varying_covs = time_varying_covariates,
        id_col = "boot_id",
        has_competing_events = FALSE,
        num_lags = c(1, 1, 8, 1, 1, 1, 8, 8, 8, 8, 8, 8, 8, 8),
        skip_AV2 = TRUE,
        shift_events_forward_one = TRUE,
        total_effect = TRUE
      )
    }),
    pattern = cross(df_boot_risk, exposure_vars),
    iteration = "list"
  ),
  tar_target(smoothed_ice_summary_death, combine_boots(smoothed_ice_estimates_boot_death))
)
