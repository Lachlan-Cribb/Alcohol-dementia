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
    "simcausal",
    "earth",
    "purrr",
    "patchwork",
    "ife",
    "mgcv",
    "gtsummary",
    "gt",
    "here",
    "ife",
    "ggthemes"
  ),
  format = "qs",
  controller = controller,
  seed = 5678
  #error = "continue"
)

tar_source()

# source target modules
source("simulation_targets.R")
source("tmle_targets.R")
source("censoring_sensitivity_targets.R")

# Analysis pipeline

list(
  # Simulation
  simulation_targets,
  ### REAL DATA ###
  # Exposure vars
  tar_target(exposure_vars, "Alc_21"),
  # merge datasets
  tar_target(joined, make_dataset()),
  # add annual indicators for dementia, cvd, cancer
  tar_target(df_events, add_event_indicators(joined, max_follow_up = outcome_follow_up)),
  # add computed alcohol variables
  tar_target(df_alc, total_weekly_alcohol(df_events, final_exposure_time = end_of_follow_up)),
  # Exclude annual visit 2 (no cognition data)
  tar_target(
    df_trimmed,
    df_alc[, .SD, .SDcols = !patterns("AV2_SDMT|AV2_COWAT|AV2_MMSE|AV2_HVLT4")]
  ),
  # add indicators for cognitive impairment outcome
  tar_target(
    df_outcomes,
    add_outcome_indicators(
      df_trimmed,
      max_follow_up = outcome_follow_up,
      minimum_tests_for_decline = 3
    )
  ),
  tar_target(
    df_capped,
    cap_follow_up(df_outcomes, end_of_follow_up, outcome_follow_up)
  ),
  tar_target(participant_selection_flow_table, participant_selection_flow(df_capped)),
  tar_target(
    participant_selection_flow_tex,
    export_participant_selection_flow_diagram(participant_selection_flow_table),
    format = "file"
  ),
  # apply eligibility criteria
  tar_target(
    df,
    df_capped[
      BL_Alc_Total > 16.8 &
        BL_Alc == 1 &
        AgeAtRand <= 80 &
        AV1_Death == 0 &
        AV1_Cind == 0 &
        AV1_Cind_Cens == 0 &
        !is.na(BL_MMSE) &
        !is.na(BL_SDMT) &
        !is.na(BL_COWAT) &
        !is.na(BL_HVLT4)
    ]
  ),

  ## Descriptives
  # missing data summary
  tar_target(
    missing_summary,
    missing_data_table(df, exposure_vars, "Cind", time_fixed_covariates, time_varying_covariates)
  ),
  tar_target(
    missing_summary_tex,
    export_missing_table(missing_summary, exposure_names = exposure_vars)
  ),
  # Alcohol histogram
  tar_target(alcohol_hist, alcohol_histogram(df)),
  # impute missing covariates and exposure values
  tar_rep(
    df_imp,
    impute(
      data = df,
      exposures = exposures,
      time_fixed_covs = time_fixed_covariates,
      covs = time_varying_covariates,
      m = 1,
      iter = 10,
      method = "cart"
    ),
    batches = 20,
    reps = 1
  ),
  # Baseline demographics table
  tar_target(baseline_demos, baseline_demo_table(df_imp[tar_batch == 1])),
  # Time smoothed TMLE targets
  tmle_targets,
  # Sensitivity analysis using different loss to follow-up definition
  cens_sensitivity_targets
)
