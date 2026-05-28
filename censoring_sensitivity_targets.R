cens_sensitivity_targets <- list(
  # impute missing covariates and exposure values
  tar_rep(
    df_imp_cens,
    impute(
      data = df_capped,
      exposures = c("AlcNo", "AlcDays"),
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
    df_alc_cens,
    total_weekly_alcohol(df_imp_cens, final_exposure_time = end_of_follow_up),
    pattern = map(df_imp_cens)
  ),
  # add indicators for cognitive impairment outcome using stricter cognition availability
  tar_target(
    df_outcomes_cens,
    add_outcome_indicators(
      df_alc_cens,
      max_follow_up = outcome_follow_up,
      minimum_tests_for_decline = 4,
      censoring_availability_data = df_capped
    ),
    pattern = map(df_alc_cens)
  ),
  # apply final eligibility criteria
  tar_target(
    df_elig_cens,
    df_outcomes_cens[AV1_Cind == 0 & AV1_Cind_Cens == 0],
    pattern = map(df_outcomes_cens)
  ),
  tar_target(
    smoothed_tmle_output_cens,
    smoothed_tmle(
      df_elig_cens,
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
    pattern = cross(df_elig_cens, exposure_vars)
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
