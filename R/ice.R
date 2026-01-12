# ICE g-formula
run_ice <- function(
  data,
  exposure,
  bl_covs,
  covs,
  final_interv_time,
  verbose = TRUE
) {
  result <- list()
  models <- list()
  times <- sort(unique(data$time))

  for (j in times) {
    risk_var0 <- paste0("risk0_", j)
    risk_var1 <- paste0("risk1_", j)
    model_var <- paste0("model_", j)
    if (j == 0) {
      form <- outcome_form("Y", bl_covs, covs, final_time = 9, 0)
      model <- glm(form, data = data, family = binomial())
      risk0 <- mean(get_haz(data, model, 0, 0, final_interv_time))
      risk1 <- mean(get_haz(data, model, 1, 0, final_interv_time))
    } else {
      risks <- get_risk(data, bl_covs, covs, j, final_interv_time)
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

get_risk <- function(data, bl_covs, covs, j, final_interv_time) {
  form <- outcome_form("Y", bl_covs, covs, final_time = 9, 0)
  model <- glm(form, data = data, family = binomial())
  data[, haz0 := get_haz(data, model, 0, j, final_interv_time)]
  data[, haz1 := get_haz(data, model, 1, j, final_interv_time)]

  # Loop backwards in time
  l <- 1
  while (l < j) {
    data$s <- data$time - l

    form0 <- outcome_form("haz0", bl_covs, covs, final_time = 9, l)
    form1 <- outcome_form("haz1", bl_covs, covs, final_time = 9, l)

    # Multiply outcome by indicator for being at risk at s+1
    lag_R <- paste0("lag", l, "_R")
    data[, `:=`(haz0 = haz0 * get(lag_R), haz1 = haz1 * get(lag_R))]

    model0 <- glm(form0, data = data[s > 0, ], family = quasibinomial())
    model1 <- glm(form1, data = data[s > 0], family = quasibinomial())
    data[s > 0, haz0 := get_haz(data[s > 0, ], model0, 0, j, final_interv_time)]
    data[s > 0, haz1 := get_haz(data[s > 0, ], model1, 1, j, final_interv_time)]
    l <- l + 1
  }

  risk0 <- mean(data[s == 1, haz0])
  risk1 <- mean(data[s == 1, haz1])
  list(risk0 = risk0, risk1 = risk1, model = model)
}

get_haz <- function(
  data,
  model,
  intervention,
  time_point,
  final_interv_time
) {
  newdata <- copy(data)
  haz_var <- paste0("haz", intervention)
  intervene_cols <- grep("^A$|_A$", names(newdata), value = TRUE)
  if (time_point > final_interv_time) {
    non_intervene <- 1:((time_point - 1) - final_interv_time)
    intervene_cols <- intervene_cols[-non_intervene]
  }
  if (intervention == 1) {
    newdata[, (intervene_cols) := 1]
  }
  if (time_point > 0) {
    predict(model, newdata = newdata, type = "response")
  } else {
    predict(model, newdata = newdata[time == time_point], type = "response")
  }
}
