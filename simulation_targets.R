simulation_targets <- list(
  ### SIMULATED DATA ###
  # true risk under always treat intervention
  tar_target(
    true_risk,
    sim_data(
      n = 10000000,
      max_time = sim_time_points,
      seed = 1234,
      true_risk = TRUE
    )
  ),
  # simulated data under natural course
  tar_rep(
    sim_df,
    sim_data(n = 1300, max_time = sim_time_points),
    batches = 200,
    reps = 1
  ),
  ## Run each estimator on simulated data
  # IPW
  tar_target(
    ipw_estimates_sim,
    ipw(
      sim_df,
      time_fixed_covs = sim_time_fixed_covs,
      time_varying_covs = sim_time_varying_covs,
      cov_histories = sim_cov_histories,
      skip_AV2 = FALSE,
      shift_events_forward_one = FALSE
    ),
    pattern = map(sim_df)
  ),
  #  time smoothed ice
  tar_target(
    smoothed_ice_estimates_sim,
    smoothed_ice(
      sim_df,
      time_fixed_covs = sim_time_fixed_covs,
      time_varying_covs = sim_time_varying_covs,
      cov_histories = sim_cov_histories,
      skip_AV2 = FALSE,
      shift_events_forward_one = FALSE
    ),
    pattern = map(sim_df)
  ),
  # time smoothed TMLE
  tar_target(
    smoothed_tmle_output_sim,
    smoothed_tmle(
      sim_df,
      time_fixed_covs = sim_time_fixed_covs,
      time_varying_covs = sim_time_varying_covs,
      cov_histories = sim_cov_histories,
      skip_AV2 = FALSE,
      shift_events_forward_one = FALSE
    ),
    pattern = map(sim_df)
  ),
  tar_target(
    smoothed_tmle_estimates_sim,
    smoothed_tmle_output_sim$estimates,
    pattern = map(smoothed_tmle_output_sim)
  ),
  tar_target(
    smoothed_tmle_weights_sim,
    smoothed_tmle_output_sim$weights,
    pattern = map(smoothed_tmle_output_sim)
  ),
  # time smoothed TMLE with superlearner
  tar_target(
    smoothed_tmle_SL_output_sim,
    smoothed_tmle(
      sim_df,
      time_fixed_covs = sim_time_fixed_covs,
      time_varying_covs = sim_time_varying_covs,
      cov_histories = sim_cov_histories,
      skip_AV2 = FALSE,
      shift_events_forward_one = FALSE,
      learners = sim_learners
    ),
    pattern = map(sim_df)
  ),
  tar_target(
    smoothed_tmle_SL_estimates_sim,
    smoothed_tmle_SL_output_sim$estimates,
    pattern = map(smoothed_tmle_SL_output_sim)
  ),
  tar_target(
    smoothed_tmle_SL_weights_sim,
    smoothed_tmle_SL_output_sim$weights,
    pattern = map(smoothed_tmle_SL_output_sim)
  ),
  ## Time-stratified TMLE with superlearner
  tar_target(
    tmle_estimates_sim_SL,
    tmle(
      sim_df,
      time_fixed_covs = sim_time_fixed_covs,
      time_varying_covs = sim_time_varying_covs,
      num_lags = 3,
      learners = sim_learners,
      folds = 1
    ),
    pattern = map(sim_df)
  ),
  # Combine estimates from LMTP fits
  tar_target(
    tmle_estimates_sim_SL_combined,
    rbindlist(
      list(
        tidy_risk(tmle_estimates_sim_SL[[2]], "A", "EYA"),
        tidy_risk(tmle_estimates_sim_SL[[3]], "A", "EY1"),
        tidy_rr(tmle_estimates_sim_SL[[3]], tmle_estimates_sim_SL[[2]], "A")
      ),
      use.names = TRUE
    )[, method := "tmle_SL"],
    pattern = map(tmle_estimates_sim_SL)
  ),

  ## Combine estimates from all estimators
  tar_target(
    all_sim_estimates,
    rbindlist(
      list(
        ipw_estimates_sim,
        smoothed_ice_estimates_sim,
        smoothed_tmle_estimates_sim,
        smoothed_tmle_SL_estimates_sim,
        tmle_estimates_sim_SL_combined
      ),
      fill = TRUE
    )
  ),
  ## Summary comparison of estimators
  tar_target(sim_results, sim_summary(all_sim_estimates, true_risk))
)
