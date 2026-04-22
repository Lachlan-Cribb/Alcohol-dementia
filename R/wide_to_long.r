# Convert data to long (person period) format
wide_to_long <- function(
  data,
  time_fixed_covs,
  time_varying_covs,
  at_risk_conditional,
  skip_AV2 = TRUE,
  shift_events_forward_one = TRUE
) {
  # All time-varying variables (base names)
  # Assumes names are A, C, Y (and D if has_competing_events) plus the provided covariates
  time_varying <- c(time_varying_covs, "A", "C", "D", "Y")

  # if skipping AV2, then remove _2 vars
  if (skip_AV2) {
    data <- data[, .SD, .SDcols = !patterns("_2$")]
  }

  # Time indexing
  time_pattern <- paste0("^(", paste(time_varying, collapse = "|"), ")_[0-9]+$")
  time_cols <- grep(time_pattern, names(data), value = TRUE)
  all_times <- sort(unique(as.integer(sub("^.*_([0-9]+)$", "\\1", time_cols))))

  # Expand to person-period (long) format
  long <- data[, c("id", time_fixed_covs), with = FALSE]
  long <- long[, .(time = all_times), by = c("id", time_fixed_covs)]

  # Add time-varying covariates one by one
  for (var in time_varying) {
    var_cols <- grep(paste0("^", var, "_[0-9]+$"), names(data), value = TRUE)

    if (length(var_cols) == 0) {
      next
    }

    var_times <- as.integer(sub(paste0("^", var, "_([0-9]+)$"), "\\1", var_cols))
    var_dt <- copy(data[, c("id", var_cols), with = FALSE])
    setnames(var_dt, var_cols, as.character(var_times))

    var_long <- melt(
      var_dt,
      id.vars = "id",
      variable.name = "time",
      value.name = var,
      variable.factor = FALSE
    )
    var_long[, time := as.integer(time)]

    long <- merge(long, var_long, by = c("id", "time"), all.x = TRUE, sort = FALSE)
  }

  # set missing pre-baseline values to zero (by definition)
  zero_vars <- c("A", "C", "D", "Y", "Cancer", "CVD_protocol")
  long[time == 0, (zero_vars) := 0]

  # Shift censoring, competing event, and outcome forward in time
  # so that they indicate event during the *next* interval
  setorder(long, id, time)
  if (shift_events_forward_one) {
    long[, Y := shift(Y, type = "lead"), by = id]
    long[, C := shift(C, type = "lead"), by = id]
    long[, D := shift(D, type = "lead"), by = id]
    # Remove final time (redundant after shift)
    long <- long[time < max(time), ]
  }

  if (at_risk_conditional) {
    # Remove rows after any event occurs
    event_cols <- intersect(c("Y", "C", "D"), names(long))
    long[, any_event := do.call(pmax, c(.SD, list(na.rm = TRUE))), by = id, .SDcols = event_cols]
    long[!is.finite(any_event), any_event := 0]
    long[, any_event := cumsum(any_event), by = id]
    long[, prev_event := shift(any_event, fill = 0), by = id]
    long <- long[prev_event == 0, ]
    long[, `:=`(any_event = NULL, prev_event = NULL)]
  }

  long
}
