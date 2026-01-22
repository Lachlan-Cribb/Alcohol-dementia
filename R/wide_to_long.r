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

  # all time-varying variables
  time_varying <- c(time_varying_covs, "A", "C", "D", "Y")

  # remove AV2 if not present
  if (is.null(data$AV2_Y)) {
    data <- data[, .SD, .SDcols = !patterns("AV2_")]
  }

  ## to long format
  time_cols <- grep("^AV[0-9]+_Y", names(data), value = TRUE)
  max_time <- max(as.integer(gsub("^AV([0-9]+)_.*", "\\1", time_cols)))

  # Create measure.vars list for melt
  measure_vars <- lapply(time_varying, \(var) {
    potential_cols <- paste0("AV", 1:max_time, "_", var)
    existing_cols <- potential_cols[potential_cols %in% names(data)]
    existing_cols
  })
  names(measure_vars) <- time_varying

  # Remove variables with no matching columns
  measure_vars <- Filter(\(cols) length(cols) > 0, measure_vars)

  # Melt to long format
  long <- melt(
    data,
    id.vars = c("id", baseline_covs),
    measure.vars = measure_vars,
    variable.name = "time"
  )

  long[, time := as.integer(time)]

  # skip time == 2 (AV2; no data)
  if (skip_AV2) {
    long[, time := ifelse(time > 1, time + 1, time)]
  }

  # shift censoring, competing event, and outcome forward in time
  # so that they indicate event during the *next* interval
  setorder(long, id, time)
  if (shift_events_forward_one) {
    long[, Y := shift(Y, type = "lead"), by = id]
    long[, C := shift(C, type = "lead"), by = id]
    long[, D := shift(D, type = "lead"), by = id]
    # Remove final time (redundant)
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
