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
    "data.table"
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
  tar_target(df_elig, apply_eligibility(df_alc))
)
