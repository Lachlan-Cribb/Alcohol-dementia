# ICE g-formula
smoothed_ice <- function(
  data,
  baseline_covs,
  time_varying_covs,
  exposure = NULL,
  cens = NULL,
  compete = NULL,
  outcome = NULL,
  id_col = "id",
  has_competing_events = TRUE,
  skip_AV2 = TRUE,
  total_effect = TRUE,
  shift_events_forward_one = TRUE,
  num_lags = NULL
) {
  # If outcome parameters provided, prepare data; otherwise assume already prepared
  if (!is.null(outcome)) {
    data <- prepare_for_est(
      data,
      exposure = exposure,
      cens = cens,
      compete = compete,
      outcome = outcome,
      baseline_covs = baseline_covs,
      time_varying_covs = time_varying_covs,
      id_col = id_col
    )
  }

  # dataset to long (person period) format
  data <- wide_to_long(
    data = data,
    baseline_covs = baseline_covs,
    time_varying_covs = time_varying_covs,
    at_risk_conditional = FALSE,
    skip_AV2 = skip_AV2,
    shift_events_forward_one = shift_events_forward_one,
    has_competing_events = has_competing_events
  )
  max_time <- length(unique(data$time))

  # If direct effect, treat death as censoring
  if (!total_effect && has_competing_events) {
    data[, C := fifelse(D == 1 & !is.na(D), 1, C)]
    data[, Y := fifelse(C == 1 & !is.na(C), NA, Y)]
    data[, D := fifelse(C == 1 & !is.na(C), NA, D)]
  }

  # reverse censoring and outcome (for consistency with Diaz paper)
  data[, `:=`(C = 1 - C, Y = 1 - Y)]

  # set uncensored (C=1) if event or competing event occurred — observed, not censored
  if (has_competing_events) {
    data[, C := fcase(D == 1 | Y == 0, 1, default = C)]
  } else {
    data[, C := fifelse(Y == 0, 1, C)]
  }

  # add lags to data
  if (has_competing_events) {
    data <- create_lags(data, c(time_varying_covs, c("A", "D")), fill = 0)
  } else {
    data <- create_lags(data, c(time_varying_covs, c("A")), fill = 0)
  }
  data <- create_lags(data, c("C", "Y"), fill = 1)

  ## First iteration (innermost expectation)
  data[, s := time]
  # Outcome fit
  tv_covs <- c(time_varying_covs, "A")
  if (!is.null(num_lags)) {
    names(num_lags) <- time_varying_covs
  }
  form <- outcome_form("s", "Y", baseline_covs, tv_covs, max_time, n_lags = num_lags)
  # fit model for observations that are at risk and uncensored
  if (has_competing_events) {
    at_risk <- data$C == 1 & data$lag1_Y & data$lag1_D == 0
  } else {
    at_risk <- data$C == 1 & data$lag1_Y
  }
  model <- glm(form, data = data[at_risk], family = quasibinomial())

  # predict for those uncensored at previous time and with no event
  observed <- data$lag1_C == 1
  if (has_competing_events) {
    at_risk <- observed & data$lag1_Y == 1 & data$lag1_D == 0
  } else {
    at_risk <- observed & data$lag1_Y == 1
  }
  at_risk[is.na(at_risk)] <- TRUE
  data[at_risk, Y0 := get_pred(data[at_risk], iter = 0, model)]
  data[at_risk, Y1 := get_pred(data[at_risk], iter = 0, model, intervention = 1)]
  # set pseudo outcome to 0 if previous event and to 1 if previous competing event
  if (has_competing_events) {
    data[observed, Y0 := fcase(lag1_Y == 0, 0, lag1_D == 1, 1, default = Y0)]
    data[observed, Y1 := fcase(lag1_Y == 0, 0, lag1_D == 1, 1, default = Y1)]
  } else {
    data[observed, Y0 := fifelse(lag1_Y == 0, 0, Y0)]
    data[observed, Y1 := fifelse(lag1_Y == 0, 0, Y1)]
  }

  ## Next iterations
  # Loop through time points (s == time from first iteration above)
  times <- seq_along(unique(data$time))
  risk <- list()
  for (l in times) {
    # risk summary
    risk[[l]] <- data.table(
      Y0 = mean(data[s == 1, Y0]),
      Y1 = mean(data[s == 1, Y1])
    )
    # loop backwards through time points
    if (l < max_time) {
      data$s <- data$time - l

      # model formulas
      form0 <- outcome_form(
        "s",
        "Y0",
        baseline_covs,
        tv_covs,
        max_time,
        l,
        n_lags = num_lags
      )
      form1 <- update(form0, Y1 ~ .)

      # Get lagged indicators for at-risk status and events
      if (has_competing_events) {
        data[, `:=`(
          C_s = get(paste0("lag", l + 1, "_C")),
          C_s1 = get(paste0("lag", l, "_C")),
          Y_s = get(paste0("lag", l + 1, "_Y")),
          D_s = get(paste0("lag", l + 1, "_D"))
        )]
      } else {
        data[, `:=`(
          C_s = get(paste0("lag", l + 1, "_C")),
          C_s1 = get(paste0("lag", l, "_C")),
          Y_s = get(paste0("lag", l + 1, "_Y"))
        )]
      }

      # subset to those with s > 0
      data <- data[s > 0]

      # Fit models
      if (has_competing_events) {
        at_risk <- data$C_s1 == 1 & data$Y_s == 1 & data$D_s == 0
      } else {
        at_risk <- data$C_s1 == 1 & data$Y_s == 1
      }
      model0 <- glm(form0, data = data[at_risk], family = quasibinomial())
      model1 <- glm(form1, data = data[at_risk], family = quasibinomial())

      # predict for those uncensored at previous time and with no event
      observed <- data$C_s == 1
      if (has_competing_events) {
        at_risk <- observed & data$Y_s == 1 & data$D_s == 0
      } else {
        at_risk <- observed & data$Y_s == 1
      }
      at_risk[is.na(at_risk)] <- TRUE
      data[at_risk, Y0 := get_pred(data[at_risk], iter = l, model0)]
      data[at_risk, Y1 := get_pred(data[at_risk], iter = l, model1, intervention = 1)]
      # set pseudo outcome to 0 if previous event and to 1 if previous competing event
      if (has_competing_events) {
        data[observed, Y0 := fcase(Y_s == 0, 0, D_s == 1, 1, default = Y0)]
        data[observed, Y1 := fcase(Y_s == 0, 0, D_s == 1, 1, default = Y1)]
      } else {
        data[observed, Y0 := fifelse(Y_s == 0, 0, Y0)]
        data[observed, Y1 := fifelse(Y_s == 0, 0, Y1)]
      }
    }
  }
  result <- rbindlist(risk)
  result[, time := seq_len(.N)]
  result[, `:=`(Y1 = 1 - Y1, Y0 = 1 - Y0)]
  result[, RR := Y1 / Y0]
  result <- melt(result, id.vars = "time", value.name = "estimate", variable.name = "estimand")
  result[, estimand := as.character(estimand)]
  result[, estimand := fcase(estimand == "Y0", "EYA", estimand == "Y1", "EY1", default = estimand)]
  result[, `:=`(method = "smoothed_ice", exposure = exposure, outcome = outcome)]
  setorder(result, time)
  result[, .(exposure, outcome, method, time, estimand, estimate)]
}

get_pred <- function(
  data,
  iter,
  model,
  intervention = NULL
) {
  updated_preds <- vector("numeric", nrow(data))
  for (i in seq_len(max(data$s))) {
    time_i <- data$s == i
    newdata <- copy(data[time_i])

    # intervene on all A's from previous time points
    if (iter == 0 && i == 1) {
      intervene_cols <- "A"
    } else if (iter == 0 && i > 1) {
      intervene_cols <- c("A", paste0("lag", 1:(i - 1), "_A"))
    } else {
      intervene_cols <- paste0("lag", iter:(iter + i - 1), "_A")
    }

    # Set treatment to 1 for "always treat" intervention
    if (!is.null(intervention)) {
      newdata[, (intervene_cols) := intervention]
    }
    updated_preds[time_i] <- predict(model, newdata = newdata, type = "response")
  }
  updated_preds
}
