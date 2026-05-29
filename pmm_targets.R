pmm_targets <- list(
  ## Sensitivity analysis using predictive mean matching for MICE
  tar_rep(
    df_imp_pmm,
    impute(
      data = df_capped,
      exposures = c("AlcNo", "AlcDays"),
      time_fixed_covs = time_fixed_covariates,
      covs = time_varying_covariates,
      m = 1,
      iter = 10,
      method = "pmm"
    ),
    batches = 20,
    reps = 1
  ),
  tar_target(
    df_alc_pmm,
    total_weekly_alcohol(df_imp_pmm, final_exposure_time = end_of_follow_up),
    pattern = map(df_imp_pmm)
  ),
  tar_target(
    df_outcomes_pmm,
    add_outcome_indicators(
      df_alc_pmm,
      max_follow_up = outcome_follow_up
    ),
    pattern = map(df_alc_pmm)
  ),
  tar_target(
    df_elig_pmm,
    df_outcomes_pmm[AV1_Cind == 0 & AV1_Cind_Cens == 0],
    pattern = map(df_outcomes_pmm)
  ),
  tar_target(
    smoothed_tmle_output_pmm,
    smoothed_tmle(
      df_elig_pmm,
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
    pattern = cross(df_elig_pmm, exposure_vars)
  ),
  tar_target(
    smoothed_tmle_estimates_pmm,
    smoothed_tmle_output_pmm$estimates,
    pattern = map(smoothed_tmle_output_pmm)
  ),
  tar_target(smoothed_tmle_summary_pmm, pool_rubin(smoothed_tmle_estimates_pmm))
)
