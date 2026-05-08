alcohol_histogram <- function(data) {
  # convert alcohol to UK standard units
  data[, AV1_Alc_Total := AV1_Alc_Total * 1.25]

  # filter to < 99th percentile
  data <- data[AV1_Alc_Total < quantile(AV1_Alc_Total, 0.99, na.rm = T)]
  plot <- ggplot(
    data,
    aes(x = AV1_Alc_Total, fill = as.factor(AV1_Alc_21), colour = as.factor(AV1_Alc_21))
  ) +
    geom_histogram() +
    bayesplot::theme_default() +
    labs(
      colour = "<
    21 UK standard drinks per week",
      fill = "<21 UK standard drinks per week",
      y = "Count",
      x = "Total reported UK standard drinks per week"
    )

  ggsave(
    "plots/histogram.png",
    plot,
    device = "png",
    width = 8,
    height = 8,
    bg = "white"
  )
}

plot_risks <- function(risk_estimates, plot_name) {
  setnames(risk_estimates, c("conf_low", "conf_high"), c("lower", "upper"))
  risk_estimates <- risk_estimates[, .SD, .SDcols = unique(names(risk_estimates))]
  risk_estimates <- risk_estimates[, !"method"]
  risks <- risk_estimates
  risks <- risks[!estimand == "RR"]
  # set labels
  risks[,
    strategy := fcase(
      exposure == "Alc_21" & estimand == "EY1",
      "≤ 21 UK standard drinks per week",
      default = "No intervention"
    )
  ]
  risks[,
    strategy := factor(
      strategy,
      levels = c(
        "No intervention",
        "≤ 21 UK standard drinks per week"
      )
    )
  ]

  plot <- ggplot(
    risks,
    aes(x = time, y = estimate * 100, colour = strategy, fill = strategy)
  ) +
    geom_line(linewidth = 0.5) +
    geom_point(size = 3) +
    geom_ribbon(aes(ymin = lower * 100, ymax = upper * 100), alpha = 0.3, linetype = 0) +
    ylim(c(0, 70)) +
    scale_x_continuous(limits = c(1, 10), breaks = c(1:10)) +
    scale_y_continuous(limits = c(0, 70), breaks = c((0:7) * 10)) +
    labs(
      x = "Time (years)",
      y = "Cumulative incidence (%)",
      colour = "Strategy",
      fill = "Strategy"
    ) +
    scale_color_manual(
      values = c("#4D4D4D", "#0072b5")
    ) +
    scale_fill_manual(
      values = c("#4D4D4D", "#0072b5")
    ) +
    theme_bw() +
    theme(
      text = element_text(family = "Times", size = 24),
      legend.background = element_rect(
        linewidth = 0.25,
        linetype = "dotted"
      ),
      strip.background = element_blank(),
      panel.grid.minor = element_blank(),
      legend.position = "bottom",
    )

  ggsave(
    here("plots", plot_name),
    plot,
    device = "png",
    width = 8,
    height = 8,
    bg = "white"
  )

  plot
}
