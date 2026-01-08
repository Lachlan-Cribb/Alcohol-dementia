# Run ICE g-formula analysis
run_ice <- function(
  data,
  exposure,
  bl_covs,
  covs
) {
  time_points <- length(unique(data$t0))

  # Build covariate terms for model formulas
  all_terms <- c(bl_covs, covs, exposure)
  all_covs <- paste(all_terms, collapse = " + ")

  # Model formulas
  outcome_formula <- as.formula(paste("Y ~", all_covs))
  censor_formula <- as.formula(paste("C ~", all_covs))

  out <- ice(
    data = data,
    time_points = time_points,
    id = "id",
    time_name = "t0",
    censor_name = "C",
    outcome_name = "Y",
    compevent_name = "D",
    comp_effect = 1,
    outcome_model = Y ~ MMSE + A,
    censor_model = C ~ MMSE + A,
    ref_idx = 0,
    estimator = pool(hazard = FALSE),
    int_descript = c("always treat"),
    intervention1.A = list(static(1))
  )

  summary(out)
}

# Prepare data for ice() function
prepare_for_ice <- function(
  data,
  outcome,
  exposures,
  bl_covs,
  covs,
  max_follow_up = 11
) {
  long <- to_long_format(
    data,
    outcome = outcome,
    exposures = exposures,
    bl_covs = bl_covs,
    covs = covs,
    max_follow_up = max_follow_up
  )

  # Rename columns to match ice() expectations
  cens_col <- paste0(outcome, "_Cens")
  compete_col <- paste0(outcome, "_Compete")

  setnames(
    long,
    c("shared_monash_id", outcome, cens_col, compete_col),
    c("id", "Y", "C", "D"),
    skip_absent = TRUE
  )

  long
}

# Transform wide format data to long format for gfoRmulaICE
to_long_format <- function(
  data,
  outcome,
  exposures,
  bl_covs,
  covs,
  max_follow_up = 11
) {
  # list of time-varying variable patterns
  tv_vars <- c(outcome, paste0(outcome, "_Cens"), paste0(outcome, "_Compete"))
  tv_vars <- c(tv_vars, exposures, covs)

  # Create measure.vars list for melt - each element is a vector of columns
  # for one time-varying variable across all time points
  # Some variables may only have measurements up to AV10
  measure_vars <- lapply(tv_vars, \(var) {
    potential_cols <- paste0("AV", 1:max_follow_up, "_", var)
    existing_cols <- potential_cols[potential_cols %in% names(data)]
    existing_cols
  })
  names(measure_vars) <- tv_vars

  # Filter out variables with no matching columns
  measure_vars <- Filter(\(cols) length(cols) > 0, measure_vars)

  # Melt to long format
  long <- data.table::melt(
    data,
    id.vars = c("shared_monash_id", bl_covs),
    measure.vars = measure_vars,
    variable.name = "time"
  )

  # Convert time to numeric (0-indexed for gfoRmulaICE)
  long[, time := as.numeric(time) - 1]
  setorder(long, shared_monash_id, time)

  # shift censoring, competing event, and outcome forward in time
  cens_var <- paste0(outcome, "_Cens")
  compete_var <- paste0(outcome, "_Compete")
  long[, (outcome) := shift(get(outcome), type = "lead"), by = shared_monash_id]
  long[,
    (cens_var) := shift(get(cens_var), type = "lead"),
    by = shared_monash_id
  ]
  long[,
    (compete_var) := shift(get(compete_var), type = "lead"),
    by = shared_monash_id
  ]

  # Remove time = 11 (now redundant) and time = 1 (no cognitive tests)
  long <- long[time < 10 & !time == 1, ]

  # Remove rows after outcome, censoring, or competing event occurs
  long[,
    any_event := cumsum(pmax(
      get(outcome),
      get(cens_var),
      get(compete_var),
      na.rm = TRUE
    )),
    by = shared_monash_id
  ]
  long <- long[
    any_event == 0 |
      (any_event == 1 &
        (get(outcome) == 1 | get(cens_var) == 1 | get(compete_var) == 1)),
  ]
  long[, any_event := NULL]

  # Remove rows with missing data in any variable except outcome
  outcome_cols <- c(outcome, cens_var, compete_var)
  non_outcome_cols <- setdiff(names(long), outcome_cols)
  long <- long[complete.cases(long[, ..non_outcome_cols]), ]

  long
}
