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
      time_fixed_covs = time_fixed_covariates,
      covs = time_varying_covariates,
      m = 2,
      iter = 10,
      method = "cart",
      id_col = "boot_id"
    ),
    pattern = map(df_boot)
  ),

  ## COGNITIVE IMPAIRMENT OUTCOME ##

  tar_target(
    smoothed_ice_estimates_boot,
    lapply(df_boot_imp, \(x) {
      smoothed_ice(
        x,
        exposure = exposure_vars,
        cens = "Cind_Cens",
        compete = "Cind_Compete",
        outcome = "Cind",
        time_fixed_covs = time_fixed_covariates,
        time_varying_covs = time_varying_covariates,
        cov_histories = cov_histories,
        id_col = "boot_id",
        skip_AV2 = TRUE,
        shift_events_forward_one = TRUE
      )
    }),
    pattern = cross(df_boot_imp, exposure_vars),
    iteration = "list"
  ),
  tar_target(smoothed_ice_summary, combine_boots(smoothed_ice_estimates_boot)),

  ## DEATH OUTCOME ##

  tar_target(
    smoothed_ice_estimates_boot_death,
    lapply(df_boot_imp, \(x) {
      smoothed_ice(
        x,
        exposure = exposure_vars,
        cens = "Death_Cens",
        compete = "Death_Compete",
        outcome = "Death",
        time_fixed_covs = time_fixed_covariates,
        time_varying_covs = time_varying_covariates,
        cov_histories = cov_histories,
        id_col = "boot_id",
        has_competing_events = FALSE,
        skip_AV2 = TRUE,
        shift_events_forward_one = TRUE
      )
    }),
    pattern = cross(df_boot_imp, exposure_vars),
    iteration = "list"
  ),
  tar_target(smoothed_ice_summary_death, combine_boots(smoothed_ice_estimates_boot_death))
)
