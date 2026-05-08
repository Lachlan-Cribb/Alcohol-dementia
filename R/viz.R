alcohol_histogram <- function(data) {
  # long format
  alc_cols <- paste0("AV", 1:10, "_Alc_Total")
  data <- melt(
    data,
    measure.vars = alc_cols,
    value.name = "Alc_Total",
    variable.name = "Time",
    variable.factor = FALSE
  )
  data[, Time := factor(Time, levels = alc_cols, labels = paste("Year", seq_along(alc_cols)))]

  # convert alcohol to UK standard units
  data[, Alc_Total := Alc_Total * 1.25]

  # filter to < 99th percentile
  data <- data[Alc_Total < quantile(Alc_Total, 0.99, na.rm = TRUE)]
  plot <- ggplot(
    data,
    aes(x = Alc_Total)
  ) +
    geom_histogram(binwidth = 2.5, boundary = 0, fill = "#4D4D4D", colour = "white") +
    facet_wrap(~Time, ncol = 5, axes = "all_x") +
    bayesplot::theme_default() +
    labs(
      y = "Count",
      x = "Total reported UK standard drinks per week"
    )

  ggsave(
    "plots/histogram.png",
    plot,
    device = "png",
    width = 12,
    height = 6,
    bg = "white"
  )
}

plot_risks <- function(risk_estimates, plot_name, ymax = 60) {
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
    ylim(c(0, ymax)) +
    scale_x_continuous(limits = c(1, 10), breaks = c(1:10)) +
    scale_y_continuous(limits = c(0, ymax), breaks = seq(0, ymax, by = 10)) +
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

ice_vs_tmle <- function(tmle_results, ice_results, plot_name) {
  shared_cols <- intersect(names(tmle_results), names(ice_results))
  risks <- rbind(tmle_results[, ..shared_cols], ice_results[, ..shared_cols])
  risks <- risks[!estimand == "RR"]

  # set method labels
  risks[, Estimator := ifelse(method == "smoothed_ice", "ICE", "TMLE")]
  # treatment labels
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
    aes(x = time, y = estimate * 100, colour = strategy, linetype = Estimator)
  ) +
    geom_line(linewidth = 0.5) +
    geom_point(size = 3) +
    ylim(c(0, 60)) +
    scale_x_continuous(limits = c(1, 10), breaks = c(1:10)) +
    scale_y_continuous(limits = c(0, 60), breaks = seq(0, 60, by = 10)) +
    labs(
      x = "Time (years)",
      y = "Cumulative incidence (%)",
      colour = "Strategy",
      linetype = "Estimator"
    ) +
    scale_color_manual(
      values = c("#4D4D4D", "#0072b5")
    ) +
    guides(
      colour = guide_legend(order = 1),
      linetype = guide_legend(order = 2)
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
      legend.box = "vertical",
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

plot_weight_histograms <- function(
  weights,
  plot_name = "tmle-weight-histograms.png",
  weight_cols = c("w_C", "w_AC"),
  truncate_threshold = 0.05,
  bins = 30
) {
  weights <- copy(as.data.table(weights))

  plot_data <- melt(
    weights,
    id.vars = "time",
    measure.vars = weight_cols,
    variable.name = "weight_type",
    value.name = "weight"
  )
  plot_data <- plot_data[is.finite(weight)]
  plot_data[,
    weight_type := fcase(
      weight_type == "w_C",
      "Censoring weights",
      weight_type == "w_AC",
      "Treatment and censoring weights",
      default = weight_type
    )
  ]

  weight_cap <- 1 / truncate_threshold

  plot <- ggplot(plot_data, aes(x = weight)) +
    geom_histogram(
      aes(y = after_stat(density)),
      bins = bins,
      fill = "#0072b5",
      colour = "white"
    ) +
    geom_vline(
      xintercept = weight_cap,
      colour = "#B00020",
      linetype = "dashed",
      linewidth = 0.6
    ) +
    facet_grid(weight_type ~ time, scales = "free_y") +
    labs(
      x = "Estimated cumulative weight",
      y = "Density",
      caption = paste0("Dashed line marks truncation threshold: ", weight_cap)
    ) +
    theme_bw() +
    theme(
      text = element_text(family = "Times", size = 18),
      strip.background = element_blank(),
      panel.grid.minor = element_blank()
    )

  ggsave(
    here("plots", plot_name),
    plot,
    device = "png",
    width = 12,
    height = 6,
    bg = "white"
  )

  plot
}
