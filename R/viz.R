plot_risks <- function(risks) {
  risks <- risks[, list(risk = mean(risk)), by = c("time", "strategy")]
  risks[,
    strategy := ifelse(strategy == "0", "No intervention", "<21 units per week")
  ]
  plot <- ggplot(risks, aes(x = time, y = risk * 100, colour = strategy)) +
    geom_line() +
    ylim(c(0, 35)) +
    scale_x_continuous(limits = c(0, 10), breaks = c(0, 2, 4, 6, 8, 10)) +
    labs(
      x = "Time (years)",
      y = "Estimated cumulative incidence (%)",
      colour = "Strategy"
    ) +
    bayesplot::theme_default()

  ggsave(
    "ICE_risks.png",
    plot,
    device = "png",
    width = 12,
    height = 8,
    bg = "white"
  )
}
