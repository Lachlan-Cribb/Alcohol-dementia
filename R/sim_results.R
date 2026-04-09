sim_summary <- function(estimates, true_risk) {
  max_time <- max(estimates$time)
  true_risk <- melt(
    true_risk,
    measure.vars = c("EY1", "EYA", "RR"),
    variable.name = "estimand",
    value.name = "true"
  )
  true_risk[, time := max_time]
  estimates <- estimates[time == max_time, ]
  results <- merge(true_risk, estimates)

  # plot estimate distribution
  plot_data <- copy(results)[estimand == "EY1"]
  plot_data[,
    method := fcase(
      method == "ipw",
      "IPW.pooled",
      method == "nice",
      "NICE.pooled",
      method == "smoothed_ice",
      "ICE.pooled",
      method == "smoothed_tmle",
      "TMLE.pooled",
      method == "smoothed_tmle_SL",
      "TMLE.SL.pooled",
      method == "tmle_SL",
      "TMLE.SL"
    )
  ]
  plot_data[, mse := mean((estimate - true)^2), by = method]
  setorder(plot_data, mse)
  plot_data[, method := factor(method, levels = unique(method))]

  plot <- ggplot(plot_data, aes(x = method, y = estimate)) +
    geom_boxplot() +
    geom_hline(aes(yintercept = mean(true))) +
    labs(y = "Estimated risk under intervention", x = "Estimator") +
    bayesplot::theme_default()

  ggsave("plots/sim_results.png", plot, device = "png", bg = "white", height = 6, width = 8)

  # result summary
  results <- results[,
    list(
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
  list(results = results, plot = plot)
}
