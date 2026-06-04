negative_outcome_ctrl_targets <- list(
  ## Add study withdrawal indicators
  tar_target(
    df_noc,
    make_withdrawal_indicator(data = df_trimmed, max_follow_up = outcome_follow_up)
  ),
  # Cap follow-up at the final visit
  tar_target(df_capped_noc, cap_follow_up_noc(df_noc, end_of_follow_up)),
  # impute missing data
  tar_rep(
    df_imp_noc,
    impute_noc(
      data = df_capped_noc,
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

  # Compute alcohol exposure variables
  tar_target(
    df_alc_noc,
    total_weekly_alcohol(df_imp_noc, final_exposure_time = end_of_follow_up),
    pattern = map(df_imp_noc)
  ),

  # add indicators for cognitive impairment eligibility criteria
  tar_target(
    df_outcomes_noc,
    add_outcome_indicators(
      df_alc_noc,
      max_follow_up = outcome_follow_up,
    ),
    pattern = map(df_alc_noc)
  ),

  # apply final eligibility criteria (cognitive impairment free at time zero)
  tar_target(
    df_elig_noc,
    df_outcomes_noc[AV1_Cind == 0 & AV1_Cind_Cens == 0],
    pattern = map(df_outcomes_noc)
  ),

  tar_target(
    smoothed_tmle_output_noc,
    smoothed_tmle(
      df_elig_noc,
      exposure = exposure_vars,
      cens = "Withdrawn_Cens",
      compete = "Withdrawn_Compete",
      outcome = "Withdrawn",
      id_col = "shared_monash_id",
      time_fixed_covs = time_fixed_covariates,
      time_varying_covs = time_varying_covariates,
      cov_histories = cov_histories,
      skip_AV2 = TRUE,
      shift_events_forward_one = TRUE,
      learners = learners
    ),
    pattern = cross(df_elig_noc, exposure_vars)
  ),
  tar_target(
    smoothed_tmle_estimates_noc,
    smoothed_tmle_output_noc$estimates,
    pattern = map(smoothed_tmle_output_noc)
  ),
  # Pool estimates using Rubin's rules
  tar_target(smoothed_tmle_summary_noc, pool_rubin(smoothed_tmle_estimates_noc)),

  # risk plot
  tar_target(risk_plot_noc, plot_risks(smoothed_tmle_summary_noc, "Withdrawn-risk-noc.png"))
)
