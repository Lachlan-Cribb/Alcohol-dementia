dr_ice <- function(data, exposure, outcome, bl_covs, covs, strategy) {
  # For total effect, set outcome to 0 if death has occurred
  data[, Y := fifelse(D == 1 & !is.na(D), 0, Y)]

  # reverse censoring (C = 1 is uncensored)
  data[, C := 1 - C]

  # standardise continuous covariates (for some superlearner algorithms)
  all_covs <- c(bl_covs, covs)
  data[, (all_covs) := lapply(.SD, my_scale), .SDcols = all_covs]

  # back to wide format
  tv_vars <- c("A", "Y", "C", "D", covs)
  id_formula <- paste(c("id", bl_covs), collapse = " + ")
  data <- dcast(
    data,
    as.formula(paste(id_formula, "~ time")),
    value.var = tv_vars
  )

  # arguments
  trt <- paste0("A_", c(1, 3:10))
  outcomes <- paste0("Y_", c(1, 3:10))
  cens <- paste0("C_", c(1, 3:10))
  compete <- paste0("D_", c(1, 3:10))
  time_vary <- lapply(c(1, 3:10), \(k) paste0(covs, "_", k))
  if (strategy == "none") {
    intervention <- NULL
  } else {
    intervention <- static_binary_on
  }

  # LMTP - looping over time, removing uncensored observations with missing
  # exposure or covariate data at each point
  out <- list()
  result <- list()
  for (i in 1:9) {
    final_time <- c(1, 3:10)[i]
    subset <- drop_missing(data, i, covs, outcomes, compete, cens)
    subset <- as.data.frame(subset)
    # first time point, outcome binomial
    print(paste0("estimating time point: ", i))
    if (i == 1) {
      out[[i]] <- lmtp_sdr(
        subset,
        trt = trt[i],
        outcome = outcomes[i],
        baseline = bl_covs,
        time_vary = time_vary[i],
        cens = cens[i],
        outcome_type = "binomial",
        shift = intervention,
        k = Inf,
        mtp = FALSE,
        id = "id",
        learners_outcome = learners,
        learners_trt = learners,
        folds = 1,
        control = lmtp_control(.trim = 0.975)
      )
    } else {
      out[[i]] <- lmtp_sdr(
        subset,
        trt = trt[1:i],
        outcome = outcomes[1:i],
        baseline = bl_covs,
        time_vary = time_vary[1:i],
        cens = cens[1:i],
        compete = compete[1:i],
        outcome_type = "survival",
        shift = intervention,
        k = Inf,
        mtp = FALSE,
        id = "id",
        learners_outcome = learners,
        learners_trt = learners,
        folds = 1,
        control = lmtp_control(.trim = 0.975)
      )
    }
    result[[i]] <- tidy(out[[i]])
  }
  result <- rbindlist(result, idcol = "time")
  result[, `:=`(exposure = exposure, outcome = outcome, strategy = strategy)]
  result[, estimate := ifelse(time == 1, 1 - estimate, estimate)]
  list(risks = result, out = out)
}

## Remove rows with missing trt/covariates before censoring
drop_missing <- function(data, time, covs, outcomes, compete, cens) {
  # Remove rows with missing treatment/covariate data before censoring
  times <- c(1, 3:10)[1:time]
  check_vars <- c("A", covs)

  rows_to_keep <- rep(TRUE, nrow(data))
  for (i in seq_along(times)) {
    k <- times[i]
    # is_at_risk: no prior outcome or competing event
    if (i == 1) {
      at_risk <- rep(TRUE, nrow(data))
      observed <- rep(TRUE, nrow(data))
    } else {
      prior_Y <- outcomes[i - 1]
      prior_D <- compete[i - 1]
      prior_C <- cens[i - 1]
      at_risk <- data[[prior_Y]] == 0 & data[[prior_D]] == 0
      observed <- data[[prior_C]] == 1
    }
    needs_data <- observed & at_risk

    # Check for missing in treatment and covariates at time k
    vars_at_k <- paste0(check_vars, "_", k)
    has_missing <- !complete.cases(data[, ..vars_at_k])

    rows_to_keep <- rows_to_keep & !(needs_data & has_missing)
  }
  data[rows_to_keep]
}
