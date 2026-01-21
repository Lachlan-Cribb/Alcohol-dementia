library(targets)
library(tarchetypes)
library(crew)
library(dotenv)
library(qs2)

# Load environment variables from the .env file
dotenv::load_dot_env()
data_dir <- Sys.getenv("DATA_DIR")
cache_dir <- Sys.getenv("CACHE_DIR")
ncpus <- 8

# set system environment variables

Sys.setenv(R_DATATABLE_NUM_THREADS = 1)
Sys.setenv(OMP_NUM_THREADS = 1)
Sys.setenv(MKL_NUM_THREADS = 1)
Sys.setenv(OPENBLAS_NUM_THREADS = 1)

# set target configs
tar_config_set(store = cache_dir)
unlink("./logs/*", recursive = FALSE)

controller <- crew_controller_local(
  options_local = crew_options_local(log_directory = "./logs"),
  workers = ncpus
)

tar_option_set(
  packages = c(
    "data.table",
    "mice",
    "ggplot2",
    "lmtp",
    "SuperLearner",
    "mgcv",
    "glmnet",
    "earth",
    "polspline",
    "survival"
  ),
  format = "qs",
  controller = controller,
  seed = 5678,
  error = "continue"
)

tar_source()

# Analysis pipeline

list(
  ### SIMULATED DATA TESTING
  # simulated data
  tar_target(sim, sim_data(500000, seed = 1234))
  ## Each estimator on simulated data
  # # non-iterative conditional expectation g-formula
  # tar_target(
  #   nice_estimates,
  #   nice(
  #     sim,
  #     exposure = "A",
  #     cens = "C",
  #     compete = "D",
  #     outcome = "Y",
  #     baseline_covs = "L0",
  #     time_varying_covs = c("L1", "L2"),
  #     covtypes = c("normal", "binary"),
  #     at_risk_conditional = TRUE,
  #     skip_AV2 = FALSE
  #   )
  # )
  # time smoothed ice
  # tar_target(
  #   sim_smoothed_ice_estimates,
  #   smoothed_ice(
  #     sim,
  #     exposure = "A",
  #     cens = "C",
  #     compete = "D",
  #     outcome = "Y",
  #     baseline_covs = "L0",
  #     time_varying_covs = c("L1", "L2"),
  #     at_risk_conditional = FALSE,
  #     skip_AV2 = FALSE,
  #     cumsum_vars = NULL
  #   )
  # ),
  # # SDR ice
  # tar_target(
  #   sim_sdr_estimates_natural,
  #   sdr(
  #     sim,
  #     exposure = "A",
  #     cens = "C",
  #     compete = "D",
  #     outcome = "Y",
  #     baseline_covs = "L0",
  #     time_varying_covs = c("L1", "L2"),
  #     at_risk_conditional = FALSE,
  #     skip_AV2 = FALSE,
  #     strategy = "natural",
  #     learners = learners
  #   )
  # ),
  # tar_target(
  #   sim_sdr_estimates_treated,
  #   sdr(
  #     sim,
  #     exposure = "A",
  #     cens = "C",
  #     compete = "D",
  #     outcome = "Y",
  #     baseline_covs = "L0",
  #     time_varying_covs = c("L1", "L2"),
  #     at_risk_conditional = FALSE,
  #     skip_AV2 = FALSE,
  #     strategy = "treat",
  #     learners = learners
  #   )
  # ),
  # # time smoothed SDR ice
  # #tar_target(sim_smoothed_sdr_estimates, smoothed_sdr(sim)),
  # # IPW
  # tar_target(
  #   sim_ipw_estimates,
  #   ipw(
  #     sim,
  #     exposure = "A",
  #     cens = "C",
  #     compete = "D",
  #     outcome = "Y",
  #     baseline_covs = "L0",
  #     time_varying_covs = c("L1", "L2"),
  #     at_risk_conditional = TRUE,
  #     skip_AV2 = FALSE
  #   )
  # )

  ### REAL DATA
  # # merge datasets
  # tar_target(joined, make_dataset()),
  # # add annual indicators for dementia, cvd, cancer
  # tar_target(df_events, add_event_indicators(joined)),
  # # add computed alcohol variables
  # tar_target(df_alc, total_weekly_alcohol(df_events)),
  # # apply alchohol eligibility criteria
  # tar_target(
  #   df_elig,
  #   df_alc[BL_Alc_Total >= 21 & BL_Alc == 1 & !is.na(AV1_Alc_Total), ]
  # ),
  # # Exclude annual visit 2 (no cognition data)
  # tar_target(
  #   df_no_av2,
  #   df_elig[, .SD, .SDcols = !patterns("AV2_SDMT|AV2_COWAT|AV2_MMSE|AV2_HVLT4")]
  # ),
  # # # bootstrap
  # # tar_rep(
  # #   df_boot,
  # #   df_elig[sample(seq_len(nrow(df_elig)), nrow(df_elig), replace = TRUE)],
  # #   batches = 10
  # # ),
  # # impute intermittently missing covariates
  # tar_target(
  #   df_imp,
  #   impute_intermittent(
  #     data = df_no_av2,
  #     exposures = exposures,
  #     bl_covs = baseline_covariates,
  #     covs = time_varying_covariates,
  #     m = 2,
  #     iter = 10,
  #     method = "cart"
  #   ),
  #   iteration = "list"
  # ),
  # # add annual outcome indicators
  # tar_target(
  #   df_outcomes,
  #   add_outcome_indicators(df_imp),
  #   pattern = map(df_imp)
  # ),
  # # remove participants with prevalent events at baseline
  # tar_target(
  #   df_event_free,
  #   df_outcomes[
  #     AV1_Death == 0 & AV1_Dementia == 0 & AV1_Cind == 0 & AV1_Cind_Cens == 0,
  #   ],
  #   pattern = map(df_outcomes)
  # ),
  # # remove participants with missing baseline covariate data
  # tar_target(
  #   df_complete,
  #   remove_missing_bl(
  #     df_event_free,
  #     baseline_covariates,
  #     time_varying_covariates
  #   ),
  #   pattern = map(df_event_free)
  # ),
  # # long format data for ICE
  # tar_target(
  #   df_long,
  #   wide_to_long(
  #     data = df_complete,
  #     exposure = "Alc_21",
  #     cens = "Cind_Cens",
  #     compete = "Cind_Compete",
  #     outcome = "Cind",
  #     baseline_covs = baseline_covariates,
  #     time_varying_covs = time_varying_covariates,
  #     at_risk_conditional = FALSE
  #   ),
  #   pattern = map(df_complete)
  # ),
  # # time smoothed ICE
  # tar_target(
  #   ice_risks_total,
  #   smoothed_ice(
  #     df_long,
  #     exposure = "Alc_21",
  #     bl_covs = baseline_covariates,
  #     covs = time_varying_covariates,
  #     final_interv_time = 10,
  #     estimand = "total_effect"
  #   ),
  #   pattern = map(df_long)
  # ),
  # #IPW
  # tar_target(
  #   ipw_natural_course,
  #   get_ipw_natural_course(
  #     df_long,
  #     baseline_covariates,
  #     time_varying_covariates
  #   ),
  #   pattern = map(df_long)
  # ),
  # tar_target(strategies, c("none", "intervention")),
  # # DR ICE
  # tar_target(
  #   dr_ice_risks,
  #   dr_ice(
  #     df_long,
  #     "Alc_21",
  #     "Cind",
  #     baseline_covariates,
  #     time_varying_covariates,
  #     strategy = strategies
  #   ),
  #   pattern = cross(df_long, strategies),
  #   iteration = "list"
  # )
)
