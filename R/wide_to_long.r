# Convert data to long (person period) format
wide_to_long <- function(
  data,
  exposure,
  cens,
  compete,
  outcome,
  baseline_covs,
  time_varying_covs,
  at_risk_conditional = FALSE,
  skip_AV2 = TRUE,
  shift_events_forward_one = TRUE
) {
  # rename id variable to id
  setnames(data, "shared_monash_id", "id", skip_absent = TRUE)

  # set exposure to "A"
  exposure_vars <- grep(exposure, names(data), value = TRUE)
  setnames(data, exposure_vars, gsub(exposure, "A", exposure_vars))

  # set outcome names to Y
  outcome_vars <- grep(paste0(outcome, "$"), names(data), value = TRUE)
  setnames(data, outcome_vars, gsub(outcome, "Y", outcome_vars))

  # set compete names to D
  compete_vars <- grep(compete, names(data), value = TRUE)
  setnames(data, compete_vars, gsub(compete, "D", compete_vars))

  # set censoring names to C
  cens_vars <- grep(cens, names(data), value = TRUE)
  setnames(data, cens_vars, gsub(cens, "C", cens_vars))

  # All time-varying variables (base names)
  # Assumes names are A, C, D, Y plus the provided covariates
  time_varying <- c(time_varying_covs, "A", "C", "D", "Y")

  # Detect max time from outcome columns (Y.0, Y.1, ...)
  # Pattern matches Y.0, Y.1, Y.10, etc.
  time_cols <- grep("^Y\\.[0-9]+$", names(data), value = TRUE)
  max_time <- max(as.integer(gsub("^Y\\.([0-9]+)$", "\\1", time_cols)))

  # Create measure.vars list for melt
  # Pattern: {var}.{time} (e.g., A.0, A.1, L1.0, L1.1)
  measure_vars <- lapply(time_varying, function(var) {
    potential_cols <- paste0(var, ".", 0:max_time)
    existing_cols <- potential_cols[potential_cols %in% names(data)]
    existing_cols
  })
  names(measure_vars) <- time_varying

  # Remove variables with no matching columns
  measure_vars <- Filter(function(cols) length(cols) > 0, measure_vars)

  # Melt to long format
  long <- melt(
    data,
    id.vars = c("id", baseline_covs),
    measure.vars = measure_vars,
    variable.name = "time"
  )

  # Convert time to 0-based integer
  # melt creates a factor "1", "2", "3"... so as.integer gives 1-based index
  long[, time := as.integer(time) - 1L]

  # skip time == 2 (AV2; no data)
  if (skip_AV2) {
    long[, time := ifelse(time > 0, time + 1, time)]
  }

  # Shift censoring, competing event, and outcome forward in time
  # so that they indicate event during the *next* interval
  setorder(long, id, time)
  if (shift_events_forward_one) {
    long[, Y := shift(Y, type = "lead"), by = id]
    long[, C := shift(C, type = "lead"), by = id]
    long[, D := shift(D, type = "lead"), by = id]
    # Remove final time (redundant after shift)
    long <- long[time < max_time, ]
  }

  if (at_risk_conditional) {
    # Remove rows after any event occurs
    long[, any_event := cumsum(pmax(Y, D, C, na.rm = TRUE)), by = id]
    long[, prev_event := shift(any_event, fill = 0), by = id]
    long <- long[prev_event == 0, ]
    long[, `:=`(any_event = NULL, prev_event = NULL)]
  }

  long
}
