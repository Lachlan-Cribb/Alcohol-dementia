tmle_targets <- list(
  # impute intermittently missing covariates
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
  # rename and select relevant variables for estimation
  tar_target(
    df_est,
    prepare_for_est(
      df_risk,
      exposure = "Alc_21",
      cens = "Cind_Cens",
      compete = "Cind_Compete",
      outcome = "Cind",
      baseline_covs = baseline_covariates,
      time_varying_covs = time_varying_covariates
    ),
    pattern = map(df_risk)
  ),
  # time smoothed TMLE
  tar_target(
    smoothed_tmle_estimates,
    smoothed_tmle(
      df_est,
      baseline_covs = baseline_covariates,
      time_varying_covs = time_varying_covariates,
      num_lags = c(1, 1, 8, 1, 1, 8, 8, 8, 8, 8, 8, 8, 8, 8),
      skip_AV2 = TRUE,
      shift_events_forward_one = TRUE
    ),
    pattern = map(df_est)
  ),
  # time smoothed TMLE with superlearning
  tar_target(
    smoothed_tmle_SL_estimates,
    smoothed_tmle(
      df_est,
      baseline_covs = baseline_covariates,
      time_varying_covs = time_varying_covariates,
      num_lags = c(1, 1, 8, 1, 1, 8, 8, 8, 8, 8, 8, 8, 8, 8),
      skip_AV2 = TRUE,
      shift_events_forward_one = TRUE,
      superlearner = TRUE,
      learners = list(
        c("SL.mean", "All"),
        c("SL.glm", "All"),
        c("SL.bayesglm_norm", "All"),
        c("SL.earth", "All"),
        c("SL.mgcv", "All")
      )
    ),
    pattern = map(df_est)
  ),
  # combine across MI
  tar_target(smoothed_tmle_summary, pool_rubin(smoothed_tmle_estimates)),
  tar_target(smoothed_tmle_SL_summary, pool_rubin(smoothed_tmle_SL_estimates))
)
