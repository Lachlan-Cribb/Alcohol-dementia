# Prepare data for ice() function
wide_to_long <- function(
  data,
  outcome,
  exposures,
  exposure,
  bl_covs,
  covs,
  max_follow_up = 11,
  estimand = "total_effect"
) {
  # Remove AV2 columns
  data <- data[, .SD, .SDcols = !patterns("AV2_")]

  ## to long format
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

  # Remove variables with no matching columns
  measure_vars <- Filter(\(cols) length(cols) > 0, measure_vars)

  # Melt to long format
  long <- data.table::melt(
    data,
    id.vars = c("shared_monash_id", bl_covs),
    measure.vars = measure_vars,
    variable.name = "time"
  )

  # Convert time to numeric (starting at zero)
  long[, time := as.numeric(time) - 1]
  # skip time == 1 (AV2; excluded)
  long[, time := ifelse(time > 0, time + 1, time)]

  # shift censoring, competing event, and outcome forward in time (k+1)
  setorder(long, shared_monash_id, time)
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

  # Remove time=10 (redundant) and time = 1 (no data)
  long[time < 10 & !time == 1, ]

  # Rename columns
  cens_col <- paste0(outcome, "_Cens")
  compete_col <- paste0(outcome, "_Compete")

  setnames(
    long,
    c("shared_monash_id", exposure, outcome, cens_col, compete_col),
    c("id", "A", "Y", "C", "D"),
    skip_absent = TRUE
  )

  # indicator for being at risk at k+1
  long[, R := ifelse(Y == 0 & D == 0, 1, 0)]

  # Remove rows with missing data in any variable except outcome
  covs <- c("A", covs)
  long <- long[complete.cases(long[, ..covs]), ]

  # sort data for lead/lag
  setorder(long, id, time)

  # Create lags
  tv_vars <- c(covs, "A", "C", "D", "Y", "R")
  time_points <- length(unique(long$time)) - 1
  for (t in 1:time_points) {
    for (var in tv_vars) {
      if (var == "R") {
        fill <- 1
      } else {
        fill <- 0
      }
      lag_t <- paste0("lag", t, "_", var)
      long[, (lag_t) := shift(get(var), t, fill = fill), by = id]
    }
  }
  if (estimand == "total_effect") {
    # For total effect, set outcome to 0 if death has occurred
    long[, Y := ifelse(D == 1, 0, Y)]
  } else {
    # if estimand is direct effect, treat death as censoring
    long[, C := ifelse(D == 1, 1, C)]
    long[, Y := ifelse(C == 1, NA, Y)]
  }

  # Remove rows after outcome, censoring, or competing event occurs
  long[, any_event := cumsum(pmax(Y, C, D, na.rm = TRUE)), by = id]
  long <- long[
    any_event == 0 | (any_event == 1 & (Y == 1 | C == 1 | D == 1)),
  ]
  long[, any_event := NULL]

  long
}
