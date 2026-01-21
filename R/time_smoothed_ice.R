# ICE g-formula
smoothed_ice <- function(
  data,
  exposure,
  cens,
  compete,
  outcome,
  baseline_covs,
  time_varying_covs,
  at_risk_conditional = FALSE,
  skip_AV2 = TRUE,
  total_effect = TRUE,
  cumsum_vars = NULL
) {
  # data to long format
  data <- wide_to_long(
    data = data,
    exposure = exposure,
    cens = cens,
    compete = compete,
    outcome = outcome,
    baseline_covs = baseline_covs,
    time_varying_covs = time_varying_covs,
    at_risk_conditional = at_risk_conditional,
    skip_AV2 = skip_AV2
  )
  max_time <- length(unique(data$time))
  if (total_effect) {
    # For total effect, set outcome to 0 if death has occurred
    data[, Y := fifelse(D == 1 & !is.na(D), 0, Y)]
  } else {
    # if estimand is direct effect, treat death as censoring
    data[, C := fifelse(D == 1 & !is.na(D), 1, C)]
    data[, Y := fifelse(C == 1 & !is.na(C), NA, Y)]
  }

  # reverse censoring and outcome (for consistency with Diaz paper)
  data[, `:=`(C = 1 - C, Y = 1 - Y)]

  # create indicator for being at risk
  data[, N := ifelse(shift(Y, fill = 1) == 1 & shift(D, fill = 0) == 0, 1, 0), by = id]

  # add lags to data
  data <- create_lags(data, time_varying_covs)

  # Add in cumsum vars for variables without lags
  # implies outcome only depends on cumsum(x)
  setorder(data, id, time)
  if (!is.null(cumsum_vars)) {
    new_cumsum_vars <- paste0(cumsum_vars, "_cumsum")
    for (i in seq_len(length(cumsum_vars))) {
      data[, (new_cumsum_vars[i]) := cumsum(get(cumsum_vars[i])), by = id]
    }
    # drop original variables and add cumsum variables into cov list
    cumsum_pattern <- paste0(cumsum_vars, "$", collapse = "|")
    time_varying_covs <- time_varying_covs[-grep(cumsum_pattern, time_varying_covs)]
    time_varying_covs <- c(time_varying_covs, new_cumsum_vars)
  } else {
    new_cumsum_vars <- NULL
  }

  # Initial outcome fit
  time_varying_covs <- c(time_varying_covs, "A")
  form <- outcome_form("time", "Y", baseline_covs, time_varying_covs, max_time)
  model <- glm(form, data = data[C == 1 & N == 1, ], family = binomial())
  print(summary(model))

  # Initial predictions
  data[, Y0 := get_pred(data, model, 0)]
  data[, Y1 := get_pred(data, model, 1)]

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
          time_varying_covs,
          max_time,
          l,
          drop_time = TRUE,
          markov = 0,
          markov_vars = new_cumsum_vars
        )
        form1 <- outcome_form(
          "s",
          "Y1",
          baseline_covs,
          time_varying_covs,
          max_time,
          l,
          drop_time = TRUE,
          markov = 0,
          markov_vars = new_cumsum_vars
        )
      } else {
        form0 <- outcome_form(
          "s",
          "Y0",
          baseline_covs,
          time_varying_covs,
          max_time,
          l,
          markov = 0,
          markov_vars = new_cumsum_vars
        )
        form1 <- outcome_form(
          "s",
          "Y1",
          baseline_covs,
          time_varying_covs,
          max_time,
          l,
          markov = 0,
          markov_vars = new_cumsum_vars
        )
      }

      # Set pseudo-outcome to zero if previous event and to 1 if previous death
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

      data[s > 0, `:=`(Y0 = N_s1 * Y0 + D_s1, Y1 = N_s1 * Y1 + D_s1)]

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
      data[s > 0, Y0 := get_pred(data[s > 0, ], model0, 0)]
      data[s > 0, Y1 := get_pred(data[s > 0, ], model1, 1)]
    }
  }
  result <- rbindlist(risk)
  result[, time := seq_len(.N)]
  result <- melt(result, id.vars = "time", value.name = "risk")
  result[, strategy := sub("Y", "", variable)]
  result[, variable := NULL]
  result[, risk := 1 - risk]
  setorder(result, time)
  result[, .(time, strategy, risk)]
}

get_pred <- function(
  data,
  model,
  intervention
) {
  newdata <- copy(data)
  intervene_cols <- grep("^A$|_A$", names(newdata), value = TRUE)
  if (intervention == 1) {
    newdata[, (intervene_cols) := 1]
  }
  predict(model, newdata = newdata, type = "response")
}
