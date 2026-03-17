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
    "earth",
    "purrr",
    "tmle",
    "dbarts",
    "patchwork"
  ),
  format = "qs",
  controller = controller,
  seed = 5678
  #error = "continue"
)

tar_source()

# source target modules
source("simulation_targets.R")
source("ice_targets.R")
source("tmle_targets.R")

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
  # Exposure vars
  tar_target(exposure_vars, c("Alc_21", "Alc_14")),
  # Time smoothed ICE g-formula
  ice_targets,
  # Time smoothed TMLE targets
  tmle_targets,
  # risk plot
  tar_target(risk_plot, plot_risks(smoothed_ice_summary, smoothed_tmle_SL_summary))
)
