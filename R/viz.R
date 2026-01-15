plot_risks <- function(risks) {
  risks <- risks[, list(risk = mean(risk)), by = c("time", "strategy")]
  risks[,
    strategy := ifelse(strategy == "0", "No intervention", "<21 units per week")
  ]
  plot <- ggplot(risks, aes(x = time, y = risk * 100, colour = strategy)) +
    geom_line() +
    ylim(c(0, 60)) +
    scale_x_continuous(limits = c(1, 10), breaks = 1:10) +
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

compare_methods <- function(ipw, ice, dr_ice1, dr_ice2) {
  ipw[, strategy := "0"]
  ice[, time := ifelse(time > 1, time + 1, time)]
  ice <- ice[strategy == "0", ]
  dr_ice1[, strategy := "0"]
  dr_ice1[, risk := 1 - estimate]
  dr_ice1[, time := ifelse(time > 1, time + 1, time)]
  dr_ice2 <- tar_read(dr_ice_risks)[[3]]$risks
  dr_ice2[, strategy := "0"]
  dr_ice2[, risk := 1 - estimate]
  dr_ice2[, time := ifelse(time > 1, time + 1, time)]
  dr_ice <- rbindlist(list(dr_ice1, dr_ice2))

  plot_data <- rbindlist(
    list(ipw = ipw, ice = ice, dr_ice = dr_ice),
    fill = TRUE,
    idcol = "method"
  )

  risks <- plot_data[,
    list(risk = mean(risk)),
    by = c("time", "strategy", "method")
  ]

  plot <- ggplot(risks, aes(x = time, y = risk * 100, colour = method)) +
    geom_line() +
    ylim(c(0, 60)) +
    scale_x_continuous(limits = c(1, 10), breaks = 1:10) +
    labs(
      x = "Time (years)",
      y = "Estimated cumulative incidence (%)",
      colour = "Strategy"
    ) +
    bayesplot::theme_default()

  ggsave(
    "methods.png",
    plot,
    device = "png",
    width = 12,
    height = 8,
    bg = "white"
  )
}
