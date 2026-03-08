simulation_targets <- list(
  ### SIMULATED DATA ###
  # true risk under always treat intervention
  tar_target(
    true_risk,
    sim_data(
      n = 1000000,
      max_time = sim_time_points,
      seed = 1234,
      true_risk = TRUE
    )
  ),
  # simulated data under natural course
  tar_rep(
    sim_df,
    sim_data(n = 1000, max_time = sim_time_points),
    batches = 300,
    reps = 1
  ),
  ## Run each estimator on simulated data
  # non-iterative conditional expectation g-formula
  tar_target(
    nice_estimates_sim,
    nice(
      sim_df,
      baseline_covs = sim_baseline_covs,
      time_varying_covs = sim_time_varying_covs,
      covtypes = c("normal", "normal", "absorbing", "absorbing", "normal", "normal"),
      num_lags = sim_num_lags,
      skip_AV2 = FALSE,
      shift_events_forward_one = FALSE
    ),
    pattern = map(sim_df)
  ),
  # IPW
  tar_target(
    ipw_estimates_sim,
    ipw(
      sim_df,
      baseline_covs = sim_baseline_covs,
      time_varying_covs = sim_time_varying_covs,
      num_lags = sim_num_lags,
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
      baseline_covs = sim_baseline_covs,
      time_varying_covs = sim_time_varying_covs,
      num_lags = sim_num_lags,
      skip_AV2 = FALSE,
      shift_events_forward_one = FALSE,
      total_effect = TRUE
    ),
    pattern = map(sim_df)
  ),
  # time smoothed TMLE
  tar_target(
    smoothed_tmle_estimates_sim,
    smoothed_tmle(
      sim_df,
      baseline_covs = sim_baseline_covs,
      time_varying_covs = sim_time_varying_covs,
      num_lags = sim_num_lags,
      skip_AV2 = FALSE,
      shift_events_forward_one = FALSE
    ),
    pattern = map(sim_df)
  ),
  # time smoothed TMLE with superlearner
  tar_target(
    smoothed_tmle_SL_estimates_sim,
    smoothed_tmle(
      sim_df,
      baseline_covs = sim_baseline_covs,
      time_varying_covs = sim_time_varying_covs,
      num_lags = sim_num_lags,
      skip_AV2 = FALSE,
      shift_events_forward_one = FALSE,
      superlearner = TRUE,
      learners = list(
        c("SL.mean", "All"),
        c("SL.glm", "All"),
        c("SL.bayesglm_norm", "All"),
        c("SL.mgcv", "All"),
        c("SL.glm", "screen.corP3"),
        c("SL.mgcv", "screen.corP3")
      )
    ),
    pattern = map(sim_df)
  ),
  # TMLE with superlearner
  tar_target(
    tmle_estimates_sim_SL,
    tmle(
      sim_df,
      baseline_covs = sim_baseline_covs,
      time_varying_covs = sim_time_varying_covs,
      num_lags = sim_time_points - 1,
      strategy = "always_treat",
      learners = list(
        c("SL.mean", "All"),
        c("SL.glm", "All"),
        c("SL.bayesglm_norm", "All"),
        c("SL.mgcv", "All"),
        c("SL.glm", "screen.corP3"),
        c("SL.mgcv", "screen.corP3")
      )
    ),
    pattern = map(sim_df)
  ),
  tar_target(
    all_sim_estimates,
    rbindlist(
      list(
        nice_estimates_sim,
        ipw_estimates_sim,
        smoothed_ice_estimates_sim,
        tmle_estimates_sim_SL,
        smoothed_tmle_estimates_sim,
        smoothed_tmle_SL_estimates_sim
      ),
      fill = TRUE
    )
  ),
  tar_target(sim_results, sim_summary(all_sim_estimates, true_risk))
)
