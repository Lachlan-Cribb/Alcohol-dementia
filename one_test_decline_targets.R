one_test_decline_targets <- list(
  ## Sensitivity analysis using at least one cognitive test for decline
  tar_target(
    df_outcomes_one,
    add_outcome_indicators(
      df_alc,
      max_follow_up = outcome_follow_up,
      minimum_tests_for_decline = 1L
    ),
    pattern = map(df_alc)
  ),
  tar_target(
    df_elig_one,
    df_outcomes_one[AV1_Cind == 0 & AV1_Cind_Cens == 0],
    pattern = map(df_outcomes_one)
  ),
  tar_target(
    smoothed_tmle_output_one,
    smoothed_tmle(
      df_elig_one,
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
    pattern = cross(df_elig_one, exposure_vars)
  ),
  tar_target(
    smoothed_tmle_estimates_one,
    smoothed_tmle_output_one$estimates,
    pattern = map(smoothed_tmle_output_one)
  ),
  tar_target(smoothed_tmle_summary_one, pool_rubin(smoothed_tmle_estimates_one))
)
