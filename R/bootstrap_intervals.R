combine_boots <- function(data) {
  # combine imputated datasets
  data <- lapply(data, \(x) rbindlist(x, idcol = "m"))
  # combine bootstrap samples
  data <- rbindlist(data, idcol = "b")
  data[, b := as.numeric(as.factor(b))]

  # parameters needing CIs
  parameters <- c("EYA", "EY1", "RR")
  times <- 1:9
  params <- expand.grid(parameters, times) |> setnames(c("parameter", "times"))

  # compute CIs for each parameter/time combination
  results <- pmap(params, \(times, parameter) get_boot_CIs(data, times, parameter))
  rbindlist(results)
}


get_boot_CIs <- function(data, selected_time, parameter) {
  data <- data[time == selected_time & estimand == parameter]
  B <- max(data$b)
  # estimate between and within mean sum of squares
  model <- aov(estimate ~ as.factor(b), data = data)
  MSB <- summary(model)[[1]]$`Mean Sq`[1]
  MSW <- summary(model)[[1]]$`Mean Sq`[2]
  # Bartlett and Hughes formulas for CIs
  sigma1 <- (MSB - MSW) / 2
  sigma1 <- ifelse(sigma1 < 0, 0, sigma1)
  sigma2 <- ifelse(sigma1 < 0, var(data$Y), MSW)
  Var <- ((1 + (1 / B)) * sigma1) + ((1 / (B * 2)) * sigma2)
  part1 <- ((((B + 1) / (B * 2))^2) * (MSB^2)) / (B - 1)
  part2 <- MSW^2 / (4 * B)
  df <- ((((B + 1) / (2 * B)) * MSB - (MSW / 2))^2) /
    (((((B + 1) / (2 * B))^2 * MSB^2) / (B - 1)) + (MSW^2 / (4 * B)))
  estimate <- mean(data$estimate)
  se <- sqrt(Var)
  lower <- estimate - qt(0.975, df) * se
  upper <- estimate + qt(0.975, df) * se

  data.table(
    time = selected_time,
    estimand = parameter,
    estimate = estimate,
    se = se,
    lower = lower,
    upper = upper,
    df = df
  )
}
