mnar_targets <- list(
  tar_target(
    baseline_sds_mnar,
    vapply(
      mnar_cognitive_tests,
      function(test) {
        sd(df_capped[[paste0("BL_", test)]], na.rm = TRUE)
      },
      numeric(1)
    )
  ),
  tar_target(
    df_outcomes_mnar,
    add_outcome_indicators(
      adjust_mnar_scores(df_alc, df_capped, baseline_sds_mnar, mnar_delta, outcome_follow_up),
      max_follow_up = outcome_follow_up
    ),
    pattern = map(df_alc)
  ),
  tar_target(
    df_elig_mnar,
    df_outcomes_mnar[AV1_Cind == 0 & AV1_Cind_Cens == 0],
    pattern = map(df_outcomes_mnar)
  ),
  tar_target(
    smoothed_tmle_output_mnar,
    smoothed_tmle(
      df_elig_mnar,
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
    pattern = cross(df_elig_mnar, exposure_vars)
  ),
  tar_target(
    smoothed_tmle_estimates_mnar,
    smoothed_tmle_output_mnar$estimates,
    pattern = map(smoothed_tmle_output_mnar)
  ),
  tar_target(smoothed_tmle_summary_mnar, pool_rubin(smoothed_tmle_estimates_mnar)),
  # risk plot
  tar_target(
    risk_plot_mnar,
    plot_risks(smoothed_tmle_summary_mnar, "Cind-risk-mnar.png")
  )
)
