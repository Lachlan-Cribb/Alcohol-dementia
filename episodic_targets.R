episodic_targets <- list(
  ## Additional analysis excluding higher per-occasion alcohol intake
  tar_target(exposure_vars_episodic, "Alc_episodic"),
  tar_target(
    df_elig_episodic,
    add_episodic_exposure(df_elig, final_exposure_time = end_of_follow_up),
    pattern = map(df_elig)
  ),
  tar_target(
    smoothed_tmle_output_episodic,
    smoothed_tmle(
      df_elig_episodic,
      exposure = exposure_vars_episodic,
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
    pattern = cross(df_elig_episodic, exposure_vars_episodic)
  ),
  tar_target(
    smoothed_tmle_estimates_episodic,
    smoothed_tmle_output_episodic$estimates,
    pattern = map(smoothed_tmle_output_episodic)
  ),
  tar_target(
    smoothed_tmle_summary_episodic,
    pool_rubin(smoothed_tmle_estimates_episodic)
  ),
  tar_target(
    risk_plot_episodic,
    plot_risks(
      smoothed_tmle_summary_episodic,
      "Cind-risk-episodic.png",
      intervention_label = "≤ 168 grams alcohol per week and\n< 40 grams per typical drinking day"
    )
  )
)
