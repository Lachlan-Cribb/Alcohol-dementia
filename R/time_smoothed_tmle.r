# ICE g-formula
smoothed_tmle <- function(
  data,
  baseline_covs,
  time_varying_covs,
  skip_AV2 = TRUE,
  shift_events_forward_one = TRUE,
  num_lags = NULL,
  superlearner = FALSE
) {
  # dataset to long (person period) format
  data <- wide_to_long(
    data = data,
    baseline_covs = baseline_covs,
    time_varying_covs = time_varying_covs,
    at_risk_conditional = FALSE,
    skip_AV2 = skip_AV2,
    shift_events_forward_one = shift_events_forward_one
  )
  max_time <- length(unique(data$time))

  # reverse censoring and outcome (for consistency with Diaz paper)
  data[, `:=`(C = 1 - C, Y = 1 - Y)]

  # set censoring to zero if earlier event
  data[, C := fcase(D == 1 | Y == 0, 1, default = C)]

  # create indicator for being at risk
  data[, N := fifelse(shift(Y, fill = 1) == 1 & shift(D, fill = 0) == 0, 1, 0), by = id]

  # add lags to data
  data <- create_lags(data, c(time_varying_covs, c("A", "D")), fill = 0)
  data <- create_lags(data, c("N", "C", "Y"), fill = 1)

  # set up number of lags for each covariate
  tv_covs <- c(time_varying_covs, "A")
  if (!is.null(num_lags)) {
    names(num_lags) <- time_varying_covs
  }

  # Compute IPW's from pooled over time model
  C_covs <- c(time_varying_covs, "A")
  weights <- estimate_weights(
    data,
    baseline_covs,
    time_varying_covs,
    C_covs,
    max_time,
    n_lags = num_lags,
    stabilise = FALSE
  )
  data <- weights$data

  # Initial outcome model fit
  form <- outcome_form(
    "time",
    "Y",
    baseline_covs,
    tv_covs,
    max_time,
    n_lags = num_lags
  )
  # fit model for observations that are at risk and uncensored
  subset <- data$C == 1 & data$N == 1 & data$D == 0
  model <- glm(form, data = data[subset], family = binomial())

  # predict for those uncensored at previous time and with no event
  observed <- data$lag1_C == 1
  data[observed, Y0 := get_pred(data[observed], time = 0, model, intervention = "natural")]
  data[observed, Y1 := get_pred(data[observed], time = 0, model, intervention = 1)]
  # set pseudo outcome to 0 if previoue event and to 1 if previous competing event
  data[observed, Y0 := fcase(lag1_Y == 0, 0, D == 1, 1, default = Y0)]
  data[observed, Y1 := fcase(lag1_Y == 0, 0, D == 1, 1, default = Y1)]

  # Loop through time points
  data$s <- data$time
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
      # correct s for absence of time == 2
      if (skip_AV2) {
        data$s <- ifelse(
          data$time > 1 & data$time <= l + 2,
          data$time - l - 1,
          data$time - l
        )
      } else {
        data$s <- data$time - l
      }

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

      # drop time if final iteration
      if (l == max_time - 1) {
        form0 <- update(form0, Y0 ~ . - s - I(s^2) - I(s^3))
        form1 <- update(form1, Y0 ~ . - s - I(s^2) - I(s^3))
      }

      # Get lagged indicators for at-risk status and events
      data[, `:=`(
        N_s = get(paste0("lag", l, "_N")),
        C_s = get(paste0("lag", l + 1, "_C")),
        C_s1 = get(paste0("lag", l, "_C")),
        Y_s = get(paste0("lag", l + 1, "_Y")),
        D_s1 = get(paste0("lag", l, "_D"))
      )]

      # subset to those with s > 0
      data <- data[s > 0]

      # Fit models
      subset <- data$C_s1 == 1 & data$N_s == 1 & data$D_s1 == 0
      model0 <- glm(form0, data = data[subset], family = quasibinomial())
      model1 <- glm(form1, data = data[subset], family = quasibinomial())

      # predict for those uncensored at previous time and with no event
      observed <- data$C_s == 1
      data[observed, Y0 := get_pred(data[observed], time = l, model0, intervention = "natural")]
      data[observed, Y1 := get_pred(data[observed], time = l, model1, intervention = 1)]
      # set pseudo outcome to 0 if previoue event and to 1 if previous competing event
      data[observed, Y0 := fcase(Y_s == 0, 0, D_s1 == 1, 1, default = Y0)]
      data[observed, Y1 := fcase(Y_s == 0, 0, D_s1 == 1, 1, default = Y1)]
    }
  }
  result <- rbindlist(risk)
  result[, time := seq_len(.N)]
  result <- melt(result, id.vars = "time", value.name = "risk")
  result[, A := sub("Y", "", variable)]
  result[, variable := NULL]
  result[, risk := 1 - risk]
  setorder(result, time)
  result[, .(time, A, risk)]
}

predict_and_update <- function(
  data,
  time,
  model,
  intervention
) {
  newdata <- copy(data)
  intervene_cols <- grep("^A$|_A$", names(data), value = TRUE)
  # Set treatment to 1 for "always treat" intervention
  if (!intervention == "natural") {
    weights <- newdata$w_treat
    newdata[, (intervene_cols) := intervention]
  } else {
    weights <- newdata$w_cens
  }
  newdata[, pred := predict(model, newdata = newdata, type = "response")]
  # updating model
  update_mod <- glm(pred ~ 1, data = newdata, weights = weights, family = quasibinomial())
}
