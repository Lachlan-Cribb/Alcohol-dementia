# ICE g-formula
run_ice <- function(
  data,
  exposure,
  bl_covs,
  covs,
  total_time_points = 9,
  final_interv_time,
  estimand = c("total_effect", "direct_effect")
) {
  if (estimand == "total_effect") {
    # For total effect, set outcome to 0 if death has occurred
    data[, Y := fifelse(D == 1 & !is.na(D), 0, Y)]
  } else {
    # if estimand is direct effect, treat death as censoring
    data[, C := fifelse(D == 1 & !is.na(D), 1, C)]
    data[, Y := fifelse(C == 1 & !is.na(C), NA, Y)]
  }

  # add lags to data
  data <- create_lags(data, covs)

  # Remove rows with missing data and C==0 (uncensored)
  covs <- c("A", covs)
  to_remove <- data$C == 0 & !complete.cases(data[, ..covs])
  data <- data[!to_remove]

  # Initial outcome fit
  form <- outcome_form(
    "time",
    "Y",
    bl_covs,
    covs,
    total_time_points = total_time_points,
    lag_time = 0
  )
  model <- glm(form, data = data[C == 0 & N == 1, ], family = binomial())
  print(summary(model))

  # Initial predictions
  data[, Y0 := get_pred(data, model, 0, final_interv_time)]
  data[, Y1 := get_pred(data, model, 1, final_interv_time)]

  # Loop through time points
  times <- seq_along(unique(data$time))
  for (l in times) {
    if (l < total_time_points) {
      # correct s for absence of time == 2
      data$s <- ifelse(
        data$time > 1 & data$time <= l + 2,
        data$time - l - 1,
        data$time - l
      )

      # create model formula
      if (l == total_time_points - 1) {
        form0 <- outcome_form(
          "s",
          "Y0",
          bl_covs,
          covs,
          total_time_points,
          l,
          drop_time = TRUE
        )
        form1 <- outcome_form(
          "s",
          "Y1",
          bl_covs,
          covs,
          total_time_points,
          l,
          drop_time = TRUE
        )
      } else {
        form0 <- outcome_form("s", "Y0", bl_covs, covs, total_time_points, l)
        form1 <- outcome_form("s", "Y1", bl_covs, covs, total_time_points, l)
      }

      # Set pseudo-outcome to zero if death at s+1 and to 1 if outcome at s+1
      N_s <- paste0("lag", l, "_N")
      C_s_plus_1 <- paste0("lag", l, "_C")
      Y_s_plus_1 <- paste0("lag", l, "_Y")
      D_s_plus_1 <- paste0("lag", l, "_D")

      data[
        s > 0,
        `:=`(
          Y0 = ifelse(get(D_s_plus_1) == 1, 0, Y0),
          Y1 = ifelse(get(D_s_plus_1) == 1, 0, Y1)
        )
      ]
      data[
        s > 0,
        `:=`(
          Y0 = ifelse(get(Y_s_plus_1) == 1, 1, Y0),
          Y1 = ifelse(get(Y_s_plus_1) == 1, 1, Y1)
        )
      ]

      model0 <- glm(
        form0,
        data = data[s > 0 & get(N_s) == 1 & get(C_s_plus_1) == 0, ],
        family = quasibinomial()
      )
      model1 <- glm(
        form1,
        data = data[s > 0 & get(N_s) == 1 & get(C_s_plus_1) == 0, ],
        family = quasibinomial()
      )
      data[s > 0, Y0 := get_pred(data[s > 0, ], model0, 0, final_interv_time)]
      data[s > 0, Y1 := get_pred(data[s > 0, ], model1, 1, final_interv_time)]
    }
  }
  result <- data[, list(risk0 = mean(Y0), risk1 = mean(Y1)), by = time]
  result <- melt(result, id.vars = "time", value.name = "risk")
  result[, strategy := sub("risk", "", variable)]
  result[, variable := NULL]
  setorder(result, time)
  result[, .(time, strategy, risk)]
}

get_pred <- function(
  data,
  model,
  intervention,
  final_interv_time
) {
  newdata <- copy(data)
  intervene_cols <- grep("^A$|_A$", names(newdata), value = TRUE)
  if (intervention == 1) {
    newdata[time <= final_interv_time, (intervene_cols) := 1]
  }
  predict(model, newdata = newdata, type = "response")
}
