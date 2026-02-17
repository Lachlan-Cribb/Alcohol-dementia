sim_summary <- function(estimates, true_risk) {
  true_risk <- melt(
    true_risk,
    measure.vars = c("EY1", "EYA", "RR"),
    variable.name = "estimand",
    value.name = "true"
  )
  true_risk[, time := 9]
  estimates <- estimates[time == 9, ]
  results <- merge(true_risk, estimates)
  results <- results[,
    list(
      method = unique(method),
      true = mean(true),
      mean_estimate = mean(estimate),
      percent_bias = (mean(estimate) - mean(true)) / mean(true) * 100,
      empirical_se = sd(estimate),
      mse = mean((estimate - true)^2),
      coverage = sum(conf_high > mean(true) & conf_low < mean(true), na.rm = T)
    ),
    by = c("method", "estimand")
  ]
  setorder(results, method)
}
