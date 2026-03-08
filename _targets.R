library(targets)
library(tarchetypes)
library(crew)
library(dotenv)
library(qs2)

# Load environment variables from the .env file
dotenv::load_dot_env()
data_dir <- Sys.getenv("DATA_DIR")
cache_dir <- Sys.getenv("CACHE_DIR")
ncpus <- as.integer(Sys.getenv("NCPUS"))

# set system environment variables

Sys.setenv(R_DATATABLE_NUM_THREADS = 1)
Sys.setenv(OMP_NUM_THREADS = 1)
Sys.setenv(MKL_NUM_THREADS = 1)
Sys.setenv(OPENBLAS_NUM_THREADS = 1)

# set target configs
tar_config_set(store = cache_dir)
unlink("./logs/*", recursive = FALSE)

# parallel config
controller <- crew_controller_local(
  options_local = crew_options_local(log_directory = "./logs"),
  workers = ncpus
)

tar_option_set(
  packages = c(
    "data.table",
    "haven",
    "rms",
    "mice",
    "ggplot2",
    "lmtp",
    "SuperLearner",
    "glmnet",
    "earth",
    "polspline",
    "survival",
    "gfoRmula",
    "simcausal",
    "earth"
  ),
  format = "qs",
  controller = controller,
  seed = 5678
  #error = "continue"
)

tar_source()

# source target modules
source("simulation_targets.R")

# Analysis pipeline

list(
  # Simulation
  simulation_targets,
  ### REAL DATA ###
  # merge datasets
  tar_target(joined, make_dataset()),
  # add annual indicators for dementia, cvd, cancer
  tar_target(df_events, add_event_indicators(joined)),
  # add computed alcohol variables
  tar_target(df_alc, total_weekly_alcohol(df_events)),
  # apply alchohol eligibility criteria
  tar_target(
    df_elig,
    df_alc[BL_Alc_Total >= 21 & BL_Alc == 1 & !is.na(AV1_Alc_Total) & AgeAtRand <= 80]
  ),
  # Exclude annual visit 2 (no cognition data)
  tar_target(df, df_elig[, .SD, .SDcols = !patterns("AV2_SDMT|AV2_COWAT|AV2_MMSE|AV2_HVLT4")]),
  # # bootstrap
  # tar_rep(
  #   df_boot,
  #   df_elig[sample(seq_len(nrow(df_elig)), nrow(df_elig), replace = TRUE)],
  #   batches = 10
  # ),
  # impute intermittently missing covariates
  tar_rep(
    df_imp,
    impute(
      data = df,
      exposures = exposures,
      bl_covs = baseline_covariates,
      covs = time_varying_covariates,
      m = 1,
      iter = 10,
      method = "cart"
    ),
    batches = 1,
    reps = 1
  ),
  # add annual outcome indicators
  tar_target(df_outcomes, add_outcome_indicators(df_imp)),
  # remove participants with prevalent events at baseline
  tar_target(
    df_risk,
    df_outcomes[AV1_Death == 0 & AV1_Dementia == 0 & AV1_Cind == 0 & AV1_Cind_Cens == 0, ]
  ),
  # rename and select relevant variables for estimation
  tar_target(
    df_est,
    prepare_for_est(
      df_risk,
      exposure = "Alc_21",
      cens = "Cind_Cens",
      compete = "Cind_Compete",
      outcome = "Cind",
      baseline_covs = baseline_covariates,
      time_varying_covs = time_varying_covariates
    )
  ),
  # time smoothed ICE
  tar_target(
    smoothed_ice_estimates,
    smoothed_ice(
      df_est,
      baseline_covs = baseline_covariates,
      time_varying_covs = time_varying_covariates,
      num_lags = c(1, 1, 8, 1, 1, 8, 8, 8, 8, 8, 8, 8, 8, 8),
      skip_AV2 = TRUE,
      shift_events_forward_one = TRUE,
      total_effect = TRUE
    )
  ),
  # IPW
  tar_target(
    ipw_estimates,
    ipw(
      df_est,
      baseline_covs = baseline_covariates,
      time_varying_covs = time_varying_covariates,
      num_lags = c(1, 1, 8, 1, 1, 8, 8, 8, 8, 8, 8, 8, 8, 8),
      skip_AV2 = TRUE,
      shift_events_forward_one = TRUE
    )
  ),
  # time smoothed TMLE
  tar_target(
    smoothed_tmle_estimates,
    smoothed_tmle(
      df_est,
      baseline_covs = baseline_covariates,
      time_varying_covs = time_varying_covariates,
      num_lags = c(1, 1, 8, 1, 1, 8, 8, 8, 8, 8, 8, 8, 8, 8),
      skip_AV2 = TRUE,
      shift_events_forward_one = TRUE
    )
  ),
  tar_target(
    smoothed_tmle_SL_estimates,
    smoothed_tmle(
      df_est,
      baseline_covs = baseline_covariates,
      time_varying_covs = time_varying_covariates,
      num_lags = c(1, 1, 8, 1, 1, 8, 8, 8, 8, 8, 8, 8, 8, 8),
      skip_AV2 = TRUE,
      shift_events_forward_one = TRUE,
      superlearner = TRUE,
      learners = list("SL.mean", "SL.glm", "SL.bayesglm_norm", "SL.mgcv", "SL.earth")
    )
  )
)
