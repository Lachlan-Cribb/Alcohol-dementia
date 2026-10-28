# IPW total-effect estimator with competing events
ipw <- function(
  data,
  time_fixed_covs,
  time_varying_covs,
  cov_histories,
  exposure = NULL,
  cens = NULL,
  compete = NULL,
  outcome = NULL,
  id_col = "id",
  skip_AV2 = TRUE,
  shift_events_forward_one = TRUE,
  learners = list(c("SL.glm_custom", "All"))
) {
  # If outcome parameters provided, prepare data; otherwise assume already prepared
  # Sets column names for outcome, treatment, censoring to Y, A, C, etc
  if (!is.null(outcome)) {
    data <- prepare_for_est(
      data,
      exposure = exposure,
      cens = cens,
      compete = compete,
      outcome = outcome,
      time_fixed_covs = time_fixed_covs,
      time_varying_covs = time_varying_covs,
      id_col = id_col
    )
  }

  # dataset to long (person period) format
  data <- wide_to_long(
    data = data,
    time_fixed_covs = time_fixed_covs,
    time_varying_covs = time_varying_covs,
    at_risk_conditional = FALSE,
    skip_AV2 = skip_AV2,
    shift_events_forward_one = shift_events_forward_one
  )

  # final time point
  max_time <- length(unique(data$time))

  # reverse censoring and outcome (for consistency with Diaz paper)
  data[, `:=`(C = 1 - C, Y = 1 - Y)]

  # set uncensored (C=1) if event or competing event occurred — observed, not censored
  data[, C := fcase(D == 1 | Y == 0, 1, default = C)]

  # add covariate histories to data
  gen_history(data, cov_histories, "id", "time")

  # add event lags to data
  data <- create_lags(data, c("C", "Y"), fill = 1)
  data <- create_lags(data, "D", fill = 0)

  # predictors for treatment and outcome models
  # current A is excluded when fitting treatment
  tv_covs <- c(time_varying_covs, "A")

  # Remove pre-baseline rows from dataset
  data <- data[time >= 1]

  ## First estimate propensity scores from pooled over time dataset
  data <- estimate_weights(data, time_fixed_covs, tv_covs, learners = learners)

  # sort by id then time
  setorder(data, id, time)

  # Young et al. (2020), equations (33)-(35): D occurs before Y within each interval.
  # h_Y conditions on current D = 0; h_D conditions on previous D = 0.
  # Use equation (34)'s risk set, resolving the inconsistent h_Y definition below (40).
  data[, `:=`(always_treat = cumprod(A * C), natural_course = cumprod(C)), by = id]
  data <- data[,
    list(
      h_Y_1 = sum((1 - Y) * lag1_Y * (1 - D) * w_AC * always_treat, na.rm = TRUE) /
        sum(lag1_Y * (1 - D) * w_AC * always_treat, na.rm = TRUE),
      h_D_1 = sum(D * lag1_Y * (1 - lag1_D) * w_AC * always_treat, na.rm = TRUE) /
        sum(lag1_Y * (1 - lag1_D) * w_AC * always_treat, na.rm = TRUE),
      h_Y_0 = sum((1 - Y) * lag1_Y * (1 - D) * w_C * natural_course, na.rm = TRUE) /
        sum(lag1_Y * (1 - D) * w_C * natural_course, na.rm = TRUE),
      h_D_0 = sum(D * lag1_Y * (1 - lag1_D) * w_C * natural_course, na.rm = TRUE) /
        sum(lag1_Y * (1 - lag1_D) * w_C * natural_course, na.rm = TRUE)
    ),
    by = time
  ]

  # Young et al., equation (40): combine the sequential hazards into total-effect risks.
  setorder(data, time)
  data[, `:=`(
    risk_1 = cumsum(
      h_Y_1 *
        (1 - h_D_1) *
        cumprod((1 - shift(h_Y_1, fill = 0)) * (1 - shift(h_D_1, fill = 0)))
    )
  )]
  data[, `:=`(
    risk_0 = cumsum(
      h_Y_0 *
        (1 - h_D_0) *
        cumprod((1 - shift(h_Y_0, fill = 0)) * (1 - shift(h_D_0, fill = 0)))
    )
  )]

  # structure output

  data[, RR := risk_1 / risk_0]
  result <- melt(
    data[, .(time, EYA = risk_0, EY1 = risk_1, RR)],
    id.vars = "time",
    variable.name = "estimand",
    value.name = "estimate"
  )
  result[, method := "ipw"]
  setorder(result, time)
  result[, .(method, time, estimand, estimate)]
}


estimate_weights <- function(
  data,
  time_fixed_covs,
  time_varying_covs,
  learners,
  truncate_threshold = 0.05
) {
  # subset that is uncensored and at risk at previous time
  observed <- data$lag1_C == 1 & data$lag1_Y == 1 & data$lag1_D == 0

  # Treatment model: P(A_k = 1 | k, Abar, Lbar)
  A_model <- fit_ensemble(
    data[observed],
    "A",
    time_fixed_covs,
    c(time_varying_covs, "A"),
    learners = learners,
    family = binomial()
  )

  # dataset for prediction (same column order as superlearner fit)
  sl_newdata <- as.data.frame(data[observed][, A_model$varNames, with = FALSE])
  data[observed, prob_A := predict(A_model, newdata = sl_newdata, onlySL = TRUE)$pred]

  # Censoring model: P(C_k = 1 | k, Abar, Lbar)
  C_model <- fit_ensemble(
    data[observed],
    "C",
    time_fixed_covs,
    c(time_varying_covs, "A"),
    learners = learners,
    family = binomial()
  )

  # dataset for prediction (same column order as superlearner fit)
  sl_newdata <- as.data.frame(data[observed][, C_model$varNames, with = FALSE])
  data[observed, prob_C := predict(C_model, newdata = sl_newdata, onlySL = TRUE)$pred]

  # Compute weights and truncate at specified threshold
  data[, w_C := pmin(cumprod(C / prob_C), 1 / truncate_threshold), by = id]
  data[, w_AC := pmin(cumprod((A * C) / (prob_A * prob_C)), 1 / truncate_threshold), by = id]

  data[]
}
