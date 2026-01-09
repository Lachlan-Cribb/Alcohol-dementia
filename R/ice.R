# ICE g-formula
run_ice <- function(
  data,
  exposure,
  bl_covs,
  covs,
  final_exposure_time,
  verbose = TRUE
) {
  result <- list()
  models <- list()
  times <- sort(unique(data$time))

  for (j in times) {
    subset <- data[time <= final_exposure_time, ]
    risk_var0 <- paste0("risk0_", j)
    risk_var1 <- paste0("risk1_", j)
    model_var <- paste0("model_", j)
    if (j == 0) {
      formula <- outcome_formula("Y", bl_covs, covs, j, final_exposure_time, 0)
      model <- glm(formula, data = data, family = binomial())
      risk0 <- mean(get_haz(subset, model, 0, 0))
      risk1 <- mean(get_haz(subset, model, 1, 0))
    } else {
      input_data <- if (j <= final_exposure_time) subset else data
      risks <- get_risk(input_data, bl_covs, covs, j, final_exposure_time)
      risk0 <- risks$risk0
      risk1 <- risks$risk1
      model <- risks$model
    }
    result[[risk_var0]] <- risk0
    result[[risk_var1]] <- risk1
    models[[model_var]] <- model
  }
  if (verbose) {
    print(lapply(models, summary))
  }
  risk <- data.table(variable = names(result), risk = unlist(result))
  risk[, time := as.integer(sub(".*_", "", variable))]
  risk[, strategy := gsub("risk|_.*", "", variable)]
  risk[, variable := NULL]
  risk[, exposure := exposure]
  risk
}

get_risk <- function(data, bl_covs, covs, j, final_exposure_time) {
  formula <- outcome_formula("Y", bl_covs, covs, j, final_exposure_time, 0)
  model <- glm(formula, data = data, family = binomial())
  data[, haz0 := get_haz(data, model, 0, j)]
  data[, haz1 := get_haz(data, model, 1, j)]

  # Loop backwards in time
  l <- 1
  while (l < j) {
    data$s <- data$time - l

    formula0 <- outcome_formula(
      "haz0",
      bl_covs,
      covs,
      j,
      final_exposure_time,
      l
    )
    formula1 <- outcome_formula(
      "haz1",
      bl_covs,
      covs,
      j,
      final_exposure_time,
      l
    )

    model0 <- glm(
      formula0,
      data = data[s > 0, ],
      family = quasibinomial()
    )
    model1 <- glm(
      formula1,
      data = data[s > 0],
      family = quasibinomial()
    )
    data[s > 0, haz0 := get_haz(data[s > 0, ], model0, 0, j)]
    data[s > 0, haz1 := get_haz(data[s > 0, ], model1, 1, j)]
    l <- l + 1
  }

  risk0 <- mean(data[s == 1, haz0])
  risk1 <- mean(data[s == 1, haz1])
  list(risk0 = risk0, risk1 = risk1, model = model)
}

get_haz <- function(data, model, intervention, time_point) {
  newdata <- copy(data)
  haz_var <- paste0("haz", intervention)
  intervene_cols <- grep("^A$|_A$", names(newdata), value = TRUE)
  if (intervention == 1) {
    newdata[, (intervene_cols) := 1]
  }
  if (time_point > 0) {
    predict(model, newdata = newdata, type = "response")
  } else {
    predict(model, newdata = newdata[time == time_point], type = "response")
  }
}

# Prepare data for ice() function
prepare_for_ice <- function(
  data,
  outcome,
  exposures,
  exposure,
  bl_covs,
  covs,
  max_follow_up = 11,
  final_exposure_time = 6
) {
  # Remove AV2 columns
  data <- data[, .SD, .SDcols = !patterns("AV2_")]

  # Remove rows with missing data in any variable except outcome
  prefices <- paste0("AV", 1:(final_exposure_time + 1), "_")
  tv_covs <- c(exposures, covs)
  tv_covs <- as.character(sapply(prefices, \(.x) paste0(.x, tv_covs)))
  exposure_cov_cols <- c(bl_covs, tv_covs)
  exposure_cov_cols <- exposure_cov_cols[-grep("AV2_", exposure_cov_cols)]
  data <- data[complete.cases(data[, ..exposure_cov_cols]), ]

  # long format
  long <- to_long_format(
    data,
    outcome = outcome,
    exposures = exposures,
    bl_covs = bl_covs,
    covs = covs,
    max_follow_up = max_follow_up
  )

  # Rename columns
  cens_col <- paste0(outcome, "_Cens")
  compete_col <- paste0(outcome, "_Compete")

  setnames(
    long,
    c("shared_monash_id", exposure, outcome, cens_col, compete_col),
    c("id", "A", "Y", "C", "D"),
    skip_absent = TRUE
  )

  # sort data for lead/lag
  setorder(long, id, time)

  # indicator for being at risk
  long[, R := ifelse(Y == 0 & D == 0, 1, 0)]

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

  # Convert time to numeric (starting at zero)
  long[, time := as.numeric(time) - 1]
  long[, time := ifelse(time > 0, time + 1, time)]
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

  # Remove time <10 (now redundant) and time = 1 (no cognitive tests)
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

  long
}
