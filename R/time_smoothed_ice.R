# ICE g-formula
run_ice <- function(
  data,
  exposure,
  bl_covs,
  covs,
  final_time = 10,
  final_interv_time,
  estimand = "total_effect"
) {
  data <- data[time <= final_time, ]
  total_time_points <- length(unique(data$time))
  if (estimand == "total_effect") {
    # For total effect, set outcome to 0 if death has occurred
    data[, Y := fifelse(D == 1 & !is.na(D), 0, Y)]
  } else {
    # if estimand is direct effect, treat death as censoring
    data[, C := fifelse(D == 1 & !is.na(D), 1, C)]
    data[, Y := fifelse(C == 1 & !is.na(C), NA, Y)]
  }

  # reverse censoring and outcome (for consistency with lmtp approach)
  data[, `:=`(C = 1 - C, Y = 1 - Y)]

  # create indicator for being at risk
  data[, N := ifelse(shift(Y, fill = 1) == 1 & shift(D, fill = 0) == 0, 1, 0)]

  # add lags to data
  data <- create_lags(data, covs)

  # replace CVD and cancer with years with CVD and cancer
  # implies outcome only depends on cumsum(CVD), cumsum(cancer)
  setorder(data, id, time)
  data[, Cancer_years := cumsum(Cancer), by = "id"]
  data[, CVD_years := cumsum(CVD_protocol), by = "id"]
  covs <- covs[-grep("CVD|Cancer", covs)]
  covs <- c(covs, c("Cancer_years", "CVD_years"))

  # Remove rows from obs at risk and with missing trt or cov data
  covs <- c("A", covs)
  observed <- data$lag1_C == 1
  at_risk <- data$N == 1
  to_remove <- (observed & at_risk) & !complete.cases(data[, ..covs])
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
  model <- glm(form, data = data[C == 1 & N == 1, ], family = binomial())
  print(summary(model))

  # Initial predictions
  data[, Y0 := get_pred(data, model, 0, final_interv_time)]
  data[, Y1 := get_pred(data, model, 1, final_interv_time)]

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
      data[s > 0, Y0 := get_pred(data[s > 0, ], model0, 0, final_interv_time)]
      data[s > 0, Y1 := get_pred(data[s > 0, ], model1, 1, final_interv_time)]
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
