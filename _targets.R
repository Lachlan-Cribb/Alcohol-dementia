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
  seed = 5678,
  error = "continue"
)

tar_source()

# source target modules
source("simulation_targets.R")
source("tmle_targets.R")
source("one_test_decline_targets.R")
source("pmm_targets.R")
source("mnar_targets.R")
source("upper_alcohol_targets.R")
source("episodic_targets.R")

# Analysis pipeline

list(
  ### SIMULATION ###
  simulation_targets,

  ### REAL DATA ###
  tar_target(exposure_vars, "Alc_21"),

  # merge raw datasets
  tar_target(joined, make_dataset()),

  # add annual indicators for dementia, cvd, cancer
  tar_target(df_events, add_event_indicators(joined, max_follow_up = outcome_follow_up)),

  # add censoring indicators for dementia, cognitive decline
  tar_target(df_cens, add_cens_indicators(df_events, max_follow_up = outcome_follow_up)),

  # Apply eligibility criteria (excluding cognitive impairment-free; --> after imputation)
  tar_target(df, apply_criteria(df_cens, end_of_follow_up)),

  # Exclude annual visit 2 (no cognition data)
  tar_target(df_trimmed, df[, .SD, .SDcols = !patterns("AV2_SDMT|AV2_COWAT|AV2_MMSE|AV2_HVLT4")]),

  # Cap follow-up at the final visit
  tar_target(df_capped, cap_follow_up(df_trimmed, end_of_follow_up)),

  # impute missing data
  tar_rep(
    df_imp,
    impute(
      data = df_capped,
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

  # Compute alcohol exposure variables
  tar_target(
    df_alc,
    total_weekly_alcohol(df_imp, final_exposure_time = end_of_follow_up),
    pattern = map(df_imp)
  ),

  # add indicators for cognitive impairment outcome
  tar_target(
    df_outcomes,
    add_outcome_indicators(
      df_alc,
      max_follow_up = outcome_follow_up,
    ),
    pattern = map(df_alc)
  ),

  # apply final eligibility criteria (cognitive impairment free at time zero)
  tar_target(df_elig, df_outcomes[AV1_Cind == 0 & AV1_Cind_Cens == 0], pattern = map(df_outcomes)),

  ## Descriptives
  # flow giagram for participant selection
  tar_target(
    participant_selection_flow_table,
    participant_selection_flow(
      data = total_weekly_alcohol(df_cens, end_of_follow_up),
      final_eligible_ids = df_elig[tar_batch == 1, shared_monash_id]
    )
  ),
  tar_target(
    participant_selection_flow_tex,
    export_participant_selection_flow_diagram(participant_selection_flow_table),
    format = "file"
  ),

  tar_target(
    median_outcome_counts,
    {
      outcomes <- c("Cind_Cens", "Death", "Decline", "Dementia", "Cind")
      cols <- paste0("AV", outcome_follow_up, "_", outcomes)
      counts <- df_elig[, lapply(.SD, sum, na.rm = TRUE), by = tar_batch, .SDcols = cols]
      data.table(outcome = outcomes, median_count = vapply(counts[, ..cols], median, numeric(1)))
    }
  ),

  # missing data summary
  tar_target(
    follow_up_summary_by_visit,
    follow_up_by_visit(df_elig[tar_batch == 1], outcome_follow_up)
  ),
  tar_target(
    missing_summary,
    missing_data_table(
      data = df_elig[tar_batch == 1],
      unimputed_data = df_capped,
      exposures = "AlcNo",
      outcome = "Cind",
      time_fixed_covs = time_fixed_covariates,
      time_varying_covs = time_varying_covariates,
      max_follow_up = end_of_follow_up,
      id_col = "shared_monash_id"
    )
  ),
  tar_target(
    missing_summary_tex,
    export_missing_table(missing_summary, exposure_names = exposure_vars)
  ),
  tar_target(
    missing_summary_by_visit,
    {
      observed <- total_weekly_alcohol(df_trimmed, outcome_follow_up)
      observed <- add_episodic_exposure(observed, outcome_follow_up)
      missing_data_by_visit(
        cohort = df_elig[tar_batch == 1],
        data = observed,
        variables = c(
          exposure_vars,
          exposure_vars_episodic,
          "AlcNo",
          "AlcDays",
          time_varying_covariates
        ),
        max_follow_up = outcome_follow_up
      )
    }
  ),
  tar_target(
    missing_summary_by_visit_docx,
    export_missing_by_visit_docx(missing_summary_by_visit),
    format = "file"
  ),

  # Alcohol intake among participants at risk at each analysis visit
  tar_target(alcohol_hist, alcohol_histogram(df_elig[tar_batch == 1], end_of_follow_up)),

  tar_target(
    incomplete_cognitive_data_plot,
    {
      plot <- plot_incomplete_cognitive_data(
        df_elig[tar_batch == 1],
        df_capped,
        outcome_follow_up
      )
      path <- here("plots", "incomplete-cognitive-data.png")
      ggsave(path, plot, width = 9, height = 7, dpi = 300, bg = "white")
      path
    },
    format = "file"
  ),

  tar_target(
    alcohol_adherence_plot,
    {
      plot <- plot_alcohol_adherence(df_elig[tar_batch == 1], end_of_follow_up)
      path <- here("plots", "alcohol-adherence.png")
      ggsave(path, plot, width = 9, height = 5.5, dpi = 300, bg = "white")
      path
    },
    format = "file"
  ),

  # Baseline demographics table
  tar_target(baseline_demos, baseline_demo_table(df_elig[tar_batch == 1]), format = "file"),
  tar_target(
    covariates_by_visit_docx,
    export_covariates_by_visit_docx(
      covariates_by_visit(df_elig[tar_batch == 1], time_varying_covariates, end_of_follow_up)
    ),
    format = "file"
  ),

  # Time smoothed TMLE targets
  tmle_targets,

  # Sensitivity analysis using one cognitive test for decline
  one_test_decline_targets,

  # Sensitivity analysis using predictive mean matching for MICE
  pmm_targets,

  # Sensitivity analysis lowering imputed cognitive scores
  mnar_targets,

  # Sensitivity analysis using upper bounds for alcohol range categories
  upper_alcohol_targets,

  # Additional analysis additionally intervening on higher per-occasion alcohol intake
  episodic_targets
)
