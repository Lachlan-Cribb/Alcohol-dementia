# ICE g-formula
smoothed_ice <- function(
  data,
  exposure,
  cens,
  compete,
  outcome,
  baseline_covs,
  time_varying_covs,
  markov_vars,
  at_risk_conditional = TRUE,
  skip_AV2 = TRUE,
  total_effect = TRUE,
  shift_events_forward_one = TRUE
) {
  # dataset to long (person period) format
  data <- wide_to_long(
    data = data,
    exposure = exposure,
    cens = cens,
    compete = compete,
    outcome = outcome,
    baseline_covs = baseline_covs,
    time_varying_covs = time_varying_covs,
    at_risk_conditional = at_risk_conditional,
    skip_AV2 = skip_AV2,
    shift_events_forward_one = shift_events_forward_one
  )
  # start time at 1
  data[, time := time + 1]
  max_time <- length(unique(data$time))

  # If total effect, set outcome to 0 if death has occurred
  # If direct effect, treat death as censoring
  if (total_effect) {
    data[, Y := fifelse(D == 1 & !is.na(D), 0, Y)]
  } else {
    data[, C := fifelse(D == 1 & !is.na(D), 1, C)]
    data[, Y := fifelse(C == 1 & !is.na(C), NA, Y)]
    data[, D := fifelse(C == 1 & !is.na(C), NA, D)]
  }

  # reverse censoring and outcome (for consistency with Diaz paper)
  data[, `:=`(C = 1 - C, Y = 1 - Y)]

  # create indicator for being at risk
  data[, N := ifelse(shift(Y, fill = 1) == 1 & shift(D, fill = 0) == 0, 1, 0), by = id]

  # add lags to data
  data <- create_lags(data, c(time_varying_covs, c("A", "D")), fill = 0)
  data <- create_lags(data, c("N", "C", "Y"), fill = 1)

  # Initial outcome fit
  all_time_varying_covs <- c(time_varying_covs, "A")
  form <- outcome_form(
    "time",
    "Y",
    baseline_covs,
    all_time_varying_covs,
    max_time,
    markov_vars = markov_vars
  )
  # fit model for observations that are at risk and uncensored
  at_risk <- data$C == 1 & data$N == 1 & data$D == 0
  model <- glm(form, data = data[at_risk], family = binomial())

  # Initial predictions
  data[, Y0 := get_pred(data, time = 0, model, intervention = "natural")]
  data[, Y1 := get_pred(data, time = 0, model, intervention = 1)]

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

      # create model formula
      if (l == max_time - 1) {
        form0 <- outcome_form(
          "s",
          "Y0",
          baseline_covs,
          all_time_varying_covs,
          max_time,
          l,
          drop_time = TRUE,
          markov = 0,
          markov_vars = markov_vars
        )
        form1 <- outcome_form(
          "s",
          "Y1",
          baseline_covs,
          all_time_varying_covs,
          max_time,
          l,
          drop_time = TRUE,
          markov = 0,
          markov_vars = markov_vars
        )
      } else {
        form0 <- outcome_form(
          "s",
          "Y0",
          baseline_covs,
          all_time_varying_covs,
          max_time,
          l,
          markov = 0,
          markov_vars = markov_vars
        )
        form1 <- outcome_form(
          "s",
          "Y1",
          baseline_covs,
          all_time_varying_covs,
          max_time,
          l,
          markov = 0,
          markov_vars = markov_vars
        )
      }

      # Get lagged indicators for at-risk status and events
      if (l == 1) {
        data[, N_s1 := N]
      } else {
        data[, N_s1 := get(paste0("lag", l - 1, "_N"))]
      }
      data[, `:=`(
        N_s = get(paste0("lag", l, "_N")),
        C_s1 = get(paste0("lag", l, "_C")),
        Y_s1 = get(paste0("lag", l, "_Y")),
        D_s1 = get(paste0("lag", l, "_D"))
      )]

      # Adjust pseudo-outcomes
      # If not at risk due to death (D_s1=1): set to 1 (no event)
      # If not at risk due to event (D_s1=0): set to 0 (had event)
      data[s > 0, `:=`(Y0 = N_s1 * Y0 + D_s1, Y1 = N_s1 * Y1 + D_s1)]

      # Fit models
      model0 <- glm(
        form0,
        data = data[s > 0 & N_s == 1 & C_s1 == 1, ],
        family = quasibinomial()
      )
      model1 <- glm(
        form1,
        data = data[s > 0 & N_s == 1 & C_s1 == 1, ],
        family = quasibinomial()
      )

      # Make predictions
      data[s > 0, Y0 := get_pred(data[s > 0, ], time = l, model0, "natural")]
      data[s > 0, Y1 := get_pred(data[s > 0, ], time = l, model1, 1)]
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

get_pred <- function(
  data,
  time,
  model,
  intervention
) {
  newdata <- copy(data)
  if (time > 0) {
    intervene_cols <- paste0("lag", time, "_A")
  } else {
    intervene_cols <- "A"
  }
  # Set treatment to 1 for "always treat" intervention
  if (!intervention == "natural") {
    newdata[, (intervene_cols) := intervention]
  }
  # For intervention == 0 (natural course), use observed A values
  predict(model, newdata = newdata, type = "response")
}
