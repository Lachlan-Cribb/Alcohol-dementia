combine_boots <- function(data) {
  # combine imputated datasets
  data <- lapply(data, \(x) rbindlist(x, idcol = "m"))
  # combine bootstrap samples
  data <- rbindlist(data, idcol = "b")
  data[, b := as.numeric(as.factor(b))]

  # parameters needing CIs
  exposures <- unique(data$exposure)
  parameters <- c("EYA", "EY1", "RR")
  times <- sort(unique(data$time))
  params <- expand.grid(exposures, parameters, times) |>
    setnames(c("exposure", "parameter", "times"))

  # compute CIs for each parameter/time combination
  results <- pmap(params, \(exposure, times, parameter) {
    get_boot_CIs(data, exposure, times, parameter)
  })
  rbindlist(results)
}


get_boot_CIs <- function(data, selected_exposure, selected_time, parameter, M = 2) {
  data <- data[time == selected_time & estimand == parameter & exposure == selected_exposure]
  B <- max(data$b)
  # estimate between and within mean sum of squares
  model <- aov(estimate ~ as.factor(b), data = data)
  MSB <- summary(model)[[1]]$`Mean Sq`[1]
  MSW <- summary(model)[[1]]$`Mean Sq`[2]
  # Bartlett and Hughes formulas for CIs
  sigma1 <- (MSB - MSW) / M
  sigma2 <- ifelse(sigma1 < 0, var(data$estimate), MSW)
  sigma1 <- max(0, sigma1)
  Var <- (1 + (1 / B)) * sigma1 + (sigma2 / (B * M))
  df_numer <- (((B + 1) / (B * M)) * MSB - (MSW / M))^2
  df_denom <- ((((B + 1) / (B * M))^2 * MSB^2) / (B - 1)) + (MSW^2 / (B * M^2 * (M - 1)))
  df <- df_numer / df_denom
  estimate <- mean(data$estimate)
  se <- sqrt(Var)
  lower <- estimate - qt(0.975, df) * se
  upper <- estimate + qt(0.975, df) * se

  data.table(
    exposure = selected_exposure,
    time = selected_time,
    estimand = parameter,
    estimate = estimate,
    se = se,
    lower = lower,
    upper = upper,
    df = df
  )
}
