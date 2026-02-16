sim_summary <- function(estimates, true_risk) {
  estimated_risk <- estimates[time == max(time) & A == 1]$risk
  percent_bias <- (mean(estimated_risk) - true_risk) / true_risk * 100
  empirical_se <- sd(estimated_risk)
  mse <- mean((estimated_risk - true_risk)^2)
  data.table(
    true_risk = true_risk,
    estimated_risk = mean(estimated_risk),
    percent_bias = percent_bias,
    empirical_se = empirical_se,
    mse = mse
  )
}
