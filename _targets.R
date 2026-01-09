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
    "gfoRmulaICE"
  ),
  format = "qs",
  controller = controller,
  seed = 5678,
  error = "continue"
)

tar_source()

# Analysis pipeline

list(
  # merge datasets
  tar_target(joined, make_dataset()),
  # add event indicators
  tar_target(df_events, add_event_indicators(joined)),
  # add computed alcohol variables
  tar_target(df_alc, total_weekly_alcohol(df_events)),
  # apply eligibility criteria
  tar_target(df_elig, apply_eligibility(df_alc)),
  # impute intermittently missing covariates
  tar_target(
    df_imp,
    impute_intermittent(
      data = df_elig,
      exposures = exposures,
      bl_covs = baseline_covariates,
      covs = time_varying_covariates,
      m = 2,
      iter = 10,
      method = "cart"
    ),
    iteration = "list"
  ),
  # prepare long format data for gfoRmulaICE
  tar_target(
    df_long,
    prepare_for_ice(
      df_imp,
      outcome = "Cind",
      exposures = exposures,
      exposure = "Alc_21",
      bl_covs = baseline_covariates,
      covs = time_varying_covariates
    ),
    pattern = map(df_imp)
  ),
  # ICE analysis
  tar_target(
    ice_risks,
    run_ice(
      df_long,
      exposure = "Alc_21",
      bl_covs = baseline_covariates,
      covs = time_varying_covariates,
      final_exposure_time = 6
    ),
    pattern = map(df_long)
  )
)
