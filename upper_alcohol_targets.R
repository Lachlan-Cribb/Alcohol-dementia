upper_alcohol_targets <- list(
  ## Sensitivity analysis using upper bounds for alcohol range categories
  tar_target(df_upper, apply_criteria_upper(df_cens, end_of_follow_up)),
  tar_target(
    df_trimmed_upper,
    df_upper[, .SD, .SDcols = !patterns("AV2_SDMT|AV2_COWAT|AV2_MMSE|AV2_HVLT4")]
  ),
  tar_target(df_capped_upper, cap_follow_up(df_trimmed_upper, end_of_follow_up)),
  tar_rep(
    df_imp_upper,
    impute(
      data = df_capped_upper,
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
    df_alc_upper,
    total_weekly_alcohol_upper(df_imp_upper, final_exposure_time = end_of_follow_up),
    pattern = map(df_imp_upper)
  ),
  tar_target(
    df_outcomes_upper,
    add_outcome_indicators(
      df_alc_upper,
      max_follow_up = outcome_follow_up
    ),
    pattern = map(df_alc_upper)
  ),
  tar_target(
    df_elig_upper,
    df_outcomes_upper[AV1_Cind == 0 & AV1_Cind_Cens == 0],
    pattern = map(df_outcomes_upper)
  ),
  tar_target(
    smoothed_tmle_output_upper,
    smoothed_tmle(
      df_elig_upper,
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
    pattern = cross(df_elig_upper, exposure_vars)
  ),
  tar_target(
    smoothed_tmle_estimates_upper,
    smoothed_tmle_output_upper$estimates,
    pattern = map(smoothed_tmle_output_upper)
  ),
  tar_target(smoothed_tmle_summary_upper, pool_rubin(smoothed_tmle_estimates_upper))
)
