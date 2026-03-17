plot_risks <- function(gcomp_estimates, tmle_estimates) {
  setnames(tmle_estimates, c("conf_low", "conf_high"), c("lower", "upper"))
  tmle_estimates <- tmle_estimates[, .SD, .SDcols = unique(names(tmle_estimates))]
  tmle_estimates <- tmle_estimates[, !"method"]
  gcomp_estimates <- gcomp_estimates[, !c("df", "se")]
  risks <- rbindlist(
    list(`ICE g-formula` = gcomp_estimates, `TMLE` = tmle_estimates),
    idcol = "Estimator"
  )
  risks[, time := ifelse(time > 1, time + 1, time)]
  # remove redundant no intervention risks
  risks <- risks[!(exposure == "Alc_14" & estimand == "EYA")]
  risks <- risks[!estimand == "RR"]
  # set labels
  risks[,
    strategy := fcase(
      exposure == "Alc_21" & estimand == "EY1",
      "≤ 21 standard drinks per week",
      exposure == "Alc_14" & estimand == "EY1",
      "≤ 14 standard drinks per week",
      default = "No intervention"
    )
  ]
  risks[,
    strategy := factor(
      strategy,
      levels = c(
        "No intervention",
        "≤ 21 standard drinks per week",
        "≤ 14 standard drinks per week"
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
    facet_wrap(~Estimator) +
    scale_color_manual(
      values = c("#4D4D4D", "#0072b5", "#bc3c29")
    ) +
    scale_fill_manual(
      values = c("white", "#0072b5", "#bc3c29")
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
    "plots/risks.png",
    plot,
    device = "png",
    width = 12,
    height = 8,
    bg = "white"
  )

  plot
}
