tmle_targets <- list(
  ### MAIN ANALYSIS ###
  ## time smoothed TMLE with superlearning
  tar_target(
    smoothed_tmle_output,
    smoothed_tmle(
      df_elig,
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
    pattern = cross(df_elig, exposure_vars)
  ),
  tar_target(
    smoothed_tmle_estimates,
    smoothed_tmle_output$estimates,
    pattern = map(smoothed_tmle_output)
  ),
  # IP weight diagnostics
  tar_target(
    smoothed_tmle_weights,
    smoothed_tmle_output$weights,
    pattern = map(smoothed_tmle_output)
  ),
  tar_target(
    smoothed_tmle_weight_histograms,
    plot_weight_histograms(smoothed_tmle_weights, "smoothed-tmle-weight-histograms.png")
  ),
  # Pool estimates using Rubin's rules
  tar_target(smoothed_tmle_summary, pool_rubin(smoothed_tmle_estimates)),

  # risk plot
  tar_target(risk_plot, plot_risks(smoothed_tmle_summary, "Cind-risk.png")),

  ### SENSITIVITY ANALYSES ###

  ## Sensitivity analysis with different time-ordering assumption
  tar_target(
    smoothed_tmle_output_order,
    smoothed_tmle(
      df_elig,
      exposure = exposure_vars,
      cens = "Cind_Cens",
      compete = "Cind_Compete",
      outcome = "Cind",
      id_col = "shared_monash_id",
      time_fixed_covs = time_fixed_covariates,
      time_varying_covs = time_varying_covariates,
      cov_histories = cov_histories_sens1,
      skip_AV2 = TRUE,
      shift_events_forward_one = TRUE,
      learners = learners
    ),
    pattern = cross(df_elig, exposure_vars)
  ),
  tar_target(
    smoothed_tmle_estimates_order,
    smoothed_tmle_output_order$estimates,
    pattern = map(smoothed_tmle_output_order)
  ),
  # Pool estimates using Rubin's rules
  tar_target(smoothed_tmle_summary_order, pool_rubin(smoothed_tmle_estimates_order)),

  ## Sensitivity analysis with fewer lag terms

  tar_target(
    smoothed_tmle_output_lags,
    smoothed_tmle(
      df_elig,
      exposure = exposure_vars,
      cens = "Cind_Cens",
      compete = "Cind_Compete",
      outcome = "Cind",
      id_col = "shared_monash_id",
      time_fixed_covs = time_fixed_covariates,
      time_varying_covs = time_varying_covariates,
      cov_histories = cov_histories_sens2,
      skip_AV2 = TRUE,
      shift_events_forward_one = TRUE,
      learners = learners
    ),
    pattern = cross(df_elig, exposure_vars)
  ),
  tar_target(
    smoothed_tmle_estimates_lags,
    smoothed_tmle_output_lags$estimates,
    pattern = map(smoothed_tmle_output_lags)
  ),
  # Pool estimates using Rubin's rules
  tar_target(smoothed_tmle_summary_lags, pool_rubin(smoothed_tmle_estimates_lags)),

  ## Sensitivity analysis with different truncation threshold
  tar_target(
    smoothed_tmle_output_trunc,
    smoothed_tmle(
      df_elig,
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
      learners = learners,
      truncate_threshold = 0.025
    ),
    pattern = cross(df_elig, exposure_vars)
  ),
  tar_target(
    smoothed_tmle_estimates_trunc,
    smoothed_tmle_output_trunc$estimates,
    pattern = map(smoothed_tmle_output_trunc)
  ),
  # IP weight diagnostics
  tar_target(
    smoothed_tmle_weights_trunc,
    smoothed_tmle_output_trunc$weights,
    pattern = map(smoothed_tmle_output_trunc)
  ),
  tar_target(
    smoothed_tmle_weight_histograms_trunc,
    plot_weight_histograms(
      smoothed_tmle_weights_trunc,
      "smoothed-tmle-weight-histograms-trunc.png",
      truncate_threshold = 0.025
    )
  ),
  # Pool estimates using Rubin's rules
  tar_target(smoothed_tmle_summary_trunc, pool_rubin(smoothed_tmle_estimates_trunc)),

  ## Sensitivity analysis with death outcome
  tar_target(
    smoothed_tmle_output_death,
    smoothed_tmle(
      df_elig,
      exposure = exposure_vars,
      cens = "Death_Cens",
      compete = "Death_Compete",
      outcome = "Death",
      id_col = "shared_monash_id",
      time_fixed_covs = time_fixed_covariates,
      time_varying_covs = time_varying_covariates,
      cov_histories = cov_histories,
      skip_AV2 = TRUE,
      shift_events_forward_one = TRUE,
      learners = learners
    ),
    pattern = cross(df_elig, exposure_vars)
  ),
  tar_target(
    smoothed_tmle_estimates_death,
    smoothed_tmle_output_death$estimates,
    pattern = map(smoothed_tmle_output_death)
  ),
  # Pool estimates using Rubin's rules
  tar_target(smoothed_tmle_summary_death, pool_rubin(smoothed_tmle_estimates_death)),
  tar_target(risk_plot_death, plot_risks(smoothed_tmle_summary_death, "Death-risk.png", ymax = 20)),

  ## Sensitivity analysis using ICE estimator
  tar_target(
    smoothed_ice_estimates,
    smoothed_ice(
      df_elig,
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
    pattern = cross(df_elig, exposure_vars)
  ),

  # pool using Rubin's rules
  tar_target(smoothed_ice_summary, pool_rubin(smoothed_ice_estimates)),
  tar_target(
    tmle_vs_ice_plot,
    ice_vs_tmle(smoothed_tmle_summary, smoothed_ice_summary, "ICE-vs-TMLE.png")
  ),

  ## sensitivity analysis using predictive mean matching for MICE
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
      max_follow_up = outcome_follow_up,
      minimum_tests_for_decline = 3,
      censoring_availability_data = df_capped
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
  tar_target(smoothed_tmle_summary_pmm, pool_rubin(smoothed_tmle_estimates_pmm)),

  ## Negative outcome control: study drop-out
  tar_target(
    completion_outcomes,
    make_completion_indicator(
      data = df_trimmed,
      eligible_data = df_elig,
      max_follow_up = outcome_follow_up
    ),
    pattern = map(df_elig)
  ),
  tar_target(
    smoothed_tmle_output_noc,
    smoothed_tmle(
      merge(
        copy(df_elig),
        completion_outcomes,
        by = "shared_monash_id",
        all.x = TRUE
      ),
      exposure = exposure_vars,
      cens = "NotCompleted_Cens",
      compete = "NotCompleted_Compete",
      outcome = "NotCompleted",
      id_col = "shared_monash_id",
      time_fixed_covs = time_fixed_covariates,
      time_varying_covs = time_varying_covariates,
      cov_histories = cov_histories,
      skip_AV2 = TRUE,
      shift_events_forward_one = TRUE,
      learners = learners
    ),
    pattern = cross(map(df_elig, completion_outcomes), exposure_vars)
  ),
  tar_target(
    smoothed_tmle_estimates_noc,
    smoothed_tmle_output_noc$estimates,
    pattern = map(smoothed_tmle_output_noc)
  ),
  tar_target(smoothed_tmle_summary_noc, pool_rubin(smoothed_tmle_estimates_noc)),
  tar_target(risk_plot_noc, plot_risks(smoothed_tmle_summary_noc, "Cind-risk-noc.png")),

  ## Negative treatment control
  tar_target(
    smoothed_tmle_output_ntc,
    smoothed_tmle(
      {
        ntc_data <- copy(df_elig[!is.na(AV1_Skn_Phy)])
        for (visit in 2:end_of_follow_up) {
          ntc_data[, paste0("AV", visit, "_Skn_Phy") := AV1_Skn_Phy]
        }
        ntc_data
      },
      exposure = "Skn_Phy",
      cens = "Cind_Cens",
      compete = "Cind_Compete",
      outcome = "Cind",
      id_col = "shared_monash_id",
      time_fixed_covs = time_fixed_covariates,
      time_varying_covs = time_varying_covariates,
      cov_histories = cov_histories_ntc,
      skip_AV2 = TRUE,
      shift_events_forward_one = TRUE,
      learners = learners,
      final_interv_year = 1
    ),
    pattern = map(df_elig)
  ),
  tar_target(
    smoothed_tmle_estimates_ntc,
    smoothed_tmle_output_ntc$estimates,
    pattern = map(smoothed_tmle_output_ntc)
  ),
  # Pool estimates using Rubin's rules
  tar_target(smoothed_tmle_summary_ntc, pool_rubin(smoothed_tmle_estimates_ntc)),

  ## Post-hoc analysis with shorter-term treatment strategy
  tar_target(
    smoothed_tmle_output_short,
    smoothed_tmle(
      df_elig,
      exposure = exposure_vars,
      cens = "Cind_Cens",
      compete = "Cind_Compete",
      outcome = "Cind",
      id_col = "shared_monash_id",
      time_fixed_covs = time_fixed_covariates,
      time_varying_covs = time_varying_covariates,
      cov_histories = cov_histories_short,
      skip_AV2 = TRUE,
      shift_events_forward_one = TRUE,
      learners = learners,
      final_interv_year = post_hoc_final_interv
    ),
    pattern = cross(df_elig, exposure_vars)
  ),
  tar_target(
    smoothed_tmle_estimates_short,
    smoothed_tmle_output_short$estimates,
    pattern = map(smoothed_tmle_output_short)
  ),
  # IP weight diagnostics
  tar_target(
    smoothed_tmle_weights_short,
    smoothed_tmle_output_short$weights,
    pattern = map(smoothed_tmle_output_short)
  ),
  tar_target(
    smoothed_tmle_weight_histograms_short,
    plot_weight_histograms(smoothed_tmle_weights_short, "smoothed-tmle-weight-histograms-short.png")
  ),
  # Pool estimates using Rubin's rules
  tar_target(smoothed_tmle_summary_short, pool_rubin(smoothed_tmle_estimates_short)),

  # risk plot
  tar_target(risk_plot_short, plot_risks(smoothed_tmle_summary_short, "Cind-risk-short.png"))
)
