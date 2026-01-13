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

  long[, time := as.numeric(time)]

  # skip time == 2 (AV2; no data)
  long[, time := ifelse(time > 1, time + 1, time)]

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

  # Remove time=11 (redundant)
  long <- long[time < 11, ]

  # Rename columns
  cens_col <- paste0(outcome, "_Cens")
  compete_col <- paste0(outcome, "_Compete")

  setnames(
    long,
    c("shared_monash_id", exposure, outcome, cens_col, compete_col),
    c("id", "A", "Y", "C", "D")
  )

  # Remove rows with missing data in uncensored observations
  covs <- c("A", covs)
  to_remove <- long$C == 0 & !complete.cases(long[, ..covs])
  long <- long[!to_remove]

  # sort data for lead/lag
  setorder(long, id, time)

  # Create lags
  tv_vars <- c(covs, "A", "C", "D", "Y")
  time_points <- length(unique(long$time)) - 1
  for (t in 1:time_points) {
    for (var in tv_vars) {
      lag_t <- paste0("lag", t, "_", var)
      long[, (lag_t) := shift(get(var), t, fill = 0), by = id]
    }
  }

  # create indicator for being at risk
  long[, N := ifelse(lag1_Y == 0 & lag1_D == 0, 1, 0)]

  # lags for at risk
  for (t in 1:time_points) {
    lag_t <- paste0("lag", t, "_N")
    long[, (lag_t) := shift(N, t, fill = 1), by = id]
  }

  long
}
