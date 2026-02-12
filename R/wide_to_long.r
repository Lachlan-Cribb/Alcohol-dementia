# Convert data to long (person period) format
wide_to_long <- function(
  data,
  baseline_covs,
  time_varying_covs,
  at_risk_conditional,
  skip_AV2 = TRUE,
  shift_events_forward_one = TRUE
) {
  # All time-varying variables (base names)
  # Assumes names are A, C, D, Y plus the provided covariates
  time_varying <- c(time_varying_covs, "A", "C", "D", "Y")

  # Detect max time from outcome columns (Y_0, Y_1, ...)
  time_cols <- grep("^Y\\_[0-9]+$", names(data), value = TRUE)
  max_time <- max(as.integer(gsub("^Y\\_([0-9]+)$", "\\1", time_cols)))

  # if skipping AV2, then remove _2 vars
  if (skip_AV2) {
    data <- data[, .SD, .SDcols = !patterns("_2$")]
  }

  # Create measure.vars list for melt
  # Pattern: {var}.{time} (e.g., A_0, A_1, L1_0, L1_1)
  measure_vars <- lapply(time_varying, function(var) {
    potential_cols <- paste0(var, "_", 0:max_time)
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

  # Convert time to integer
  long[, time := as.integer(time)]

  # if skipping AV2, then set time = 1, 3, 4, ....
  if (skip_AV2) {
    long[, time := ifelse(time > 1, time + 1, time)]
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
