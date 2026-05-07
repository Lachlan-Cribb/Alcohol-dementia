tmle_targets <- list(
  ## MAIN ANALYSIS ##

  # impute missing covariates and intermittently missing cognitive outcomes
  tar_rep(
    df_imp,
    impute(
      data = df,
      exposures = exposures,
      time_fixed_covs = time_fixed_covariates,
      covs = time_varying_covariates,
      m = 1,
      iter = 10,
      method = "cart"
    ),
    batches = 10,
    reps = 1
  ),

  # time smoothed TMLE
  tar_target(
    smoothed_tmle_estimates,
    smoothed_tmle(
      df_imp,
      exposure = exposure_vars,
      cens = "Cind_Cens",
      compete = "Cind_Compete",
      outcome = "Cind",
      id_col = "shared_monash_id",
      time_fixed_covs = time_fixed_covariates,
      time_varying_covs = time_varying_covariates,
      cov_histories = cov_histories,
      skip_AV2 = TRUE,
      shift_events_forward_one = TRUE
    ),
    pattern = cross(df_imp, exposure_vars)
  ),
  # time smoothed TMLE with superlearning
  tar_target(
    smoothed_tmle_SL_estimates,
    smoothed_tmle(
      df_imp,
      exposure = exposure_vars,
      cens = "Cind_Cens",
      compete = "Cind_Compete",
      outcome = "Cind",
      id_col = "shared_monash_id",
      time_fixed_covs = time_fixed_covariates,
      time_varying_covs = time_varying_covariates,
      cov_histories = cov_histories,
      skip_AV2 = TRUE,
      shift_events_forward_one = TRUE,
      learners = learners
    ),
    pattern = cross(df_imp, exposure_vars)
  ),
  # Pool estimates using Rubin's rules
  tar_target(smoothed_tmle_summary, pool_rubin(smoothed_tmle_estimates)),
  tar_target(smoothed_tmle_SL_summary, pool_rubin(smoothed_tmle_SL_estimates)),

  # risk plot
  tar_target(risk_plot, plot_risks(smoothed_tmle_SL_summary)),

  ## SENSITIVITY ANALYSES

  # Sensitivity analysis with different time-ordering assumption
  tar_target(
    smoothed_tmle_estimates_sens1,
    smoothed_tmle(
      df_imp,
      exposure = exposure_vars,
      cens = "Cind_Cens",
      compete = "Cind_Compete",
      outcome = "Cind",
      id_col = "shared_monash_id",
      time_fixed_covs = time_fixed_covariates,
      time_varying_covs = time_varying_covariates,
      cov_histories = cov_histories_sens1,
      skip_AV2 = TRUE,
      shift_events_forward_one = TRUE
    ),
    pattern = cross(df_imp, exposure_vars)
  ),
  # Pool estimates using Rubin's rules
  tar_target(smoothed_tmle_summary_sens1, pool_rubin(smoothed_tmle_estimates_sens1)),

  # Sensitivity analysis using ICE estimator
  tar_target(
    smoothed_ice_estimates,
    smoothed_ice(
      df_imp,
      exposure = exposure_vars,
      cens = "Cind_Cens",
      compete = "Cind_Compete",
      outcome = "Cind",
      id_col = "shared_monash_id",
      time_fixed_covs = time_fixed_covariates,
      time_varying_covs = time_varying_covariates,
      cov_histories = cov_histories_sens1,
      skip_AV2 = TRUE,
      shift_events_forward_one = TRUE
    ),
    pattern = cross(df_imp, exposure_vars)
  ),

  # pool using Rubin's rules
  tar_target(smoothed_ice_summary, pool_rubin(smoothed_ice_estimates))
)
