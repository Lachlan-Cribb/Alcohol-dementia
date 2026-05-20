cens_sensitivity_targets <- list(
  # add indicators for cognitive impairment outcome
  tar_target(
    df_outcomes_cens,
    add_outcome_indicators(
      df_trimmed,
      max_follow_up = outcome_follow_up,
      minimum_tests_for_decline = 3
    )
  ),
  tar_target(
    df_capped_cens,
    cap_follow_up(df_outcomes_cens, end_of_follow_up, outcome_follow_up)
  ),
  # apply eligibility criteria
  tar_target(
    df_cens,
    df_capped_cens[
      BL_Alc_Total > 16.8 &
        BL_Alc == 1 &
        AgeAtRand <= 80 &
        AV1_Death == 0 &
        AV1_Cind == 0 &
        AV1_Cind_Cens == 0 &
        !is.na(BL_MMSE) &
        !is.na(BL_SDMT) &
        !is.na(BL_COWAT) &
        !is.na(BL_HVLT4)
    ]
  ),
  # impute missing covariates and exposure values
  tar_rep(
    df_imp_cens,
    impute(
      data = df_cens,
      exposures = exposures,
      time_fixed_covs = time_fixed_covariates,
      covs = time_varying_covariates,
      m = 1,
      iter = 10,
      method = "cart"
    ),
    batches = 20,
    reps = 1
  ),
  tar_target(
    smoothed_tmle_output_cens,
    smoothed_tmle(
      df_imp_cens,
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
    pattern = cross(df_imp_cens, exposure_vars)
  ),
  tar_target(
    smoothed_tmle_estimates_cens,
    smoothed_tmle_output_cens$estimates,
    pattern = map(smoothed_tmle_output_cens)
  ),

  # Pool estimates using Rubin's rules
  tar_target(smoothed_tmle_summary_cens, pool_rubin(smoothed_tmle_estimates_cens)),

  # risk plot
  tar_target(risk_plot_cens, plot_risks(smoothed_tmle_summary_cens, "Cind-risk-cens.png"))
)
