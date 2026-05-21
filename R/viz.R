alcohol_histogram <- function(data) {
  # long format
  alc_cols <- grep("^AV[0-9]+_Alc_Total$", names(data), value = TRUE)
  alc_times <- as.integer(sub("^AV([0-9]+)_Alc_Total$", "\\1", alc_cols))
  alc_order <- order(alc_times)
  alc_cols <- alc_cols[alc_order]
  alc_times <- alc_times[alc_order]
  adherent_cols <- paste0("AV", alc_times, "_Alc_21")
  missing_adherent_cols <- setdiff(adherent_cols, names(data))

  if (length(missing_adherent_cols) > 0) {
    stop(
      sprintf(
        "Data are missing required adherence columns: %s",
        paste(missing_adherent_cols, collapse = ", ")
      ),
      call. = FALSE
    )
  }

  plot_data <- copy(data)
  plot_data[, row_id := .I]
  plot_data <- melt(
    plot_data,
    id.vars = "row_id",
    measure.vars = list(alc_cols, adherent_cols),
    value.name = c("Alc_Total", "Alc_21"),
    variable.name = "time_index",
    variable.factor = FALSE
  )
  plot_data[, time := alc_times[as.integer(time_index)]]
  setorder(plot_data, row_id, time)
  plot_data[,
    remains_adherent := cummin(as.integer(!is.na(Alc_21) & Alc_21 == 1)) == 1,
    by = row_id
  ]
  plot_data[, Time := factor(time, levels = alc_times, labels = as.character(alc_times - 1L))]

  # convert alcohol to UK standard units
  plot_data[, Alc_Total := Alc_Total * 1.25]

  # filter to < 99th percentile
  plot_data <- plot_data[Alc_Total < quantile(Alc_Total, 0.99, na.rm = TRUE)]
  plot_data <- plot_data[!is.na(Alc_Total)]

  overall <- copy(plot_data)
  overall[, sample := "Overall sample"]
  adherent <- copy(plot_data[remains_adherent == TRUE])
  adherent[, sample := "Remained adherent to <= 21 UK standard drinks/week"]
  plot_data <- rbindlist(list(overall, adherent), use.names = TRUE)
  plot_data[,
    sample := factor(
      sample,
      levels = c(
        "Overall sample",
        "Remained adherent to <= 21 UK standard drinks/week"
      )
    )
  ]

  plot <- ggplot(
    plot_data,
    aes(x = Time, y = Alc_Total, fill = sample)
  ) +
    geom_boxplot(alpha = 0.6, position = position_dodge2(width = 0.75, preserve = "single")) +
    bayesplot::theme_default() +
    scale_fill_manual(values = c("#4D4D4D", "#0072b5")) +
    labs(
      y = "Total reported UK standard drinks per week",
      x = "Time",
      fill = NULL
    ) +
    theme(legend.position = "bottom", text = element_text(family = "Times", size = 24))

  ggsave(
    "plots/alcohol-boxplot.png",
    plot,
    device = "png",
    width = 12,
    height = 8,
    bg = "white"
  )

  plot
}

plot_risks <- function(risk_estimates, plot_name, ymax = 40) {
  setnames(risk_estimates, c("conf.low", "conf.high"), c("lower", "upper"))
  risk_estimates <- risk_estimates[, .SD, .SDcols = unique(names(risk_estimates))]
  risk_estimates <- risk_estimates[, !"method"]
  risks <- risk_estimates
  risks <- risks[estimand %in% c("EYA", "EY1")]

  # set <0 CI limits to 0
  risks <- risks[, lower := ifelse(lower < 0, 0, lower)]

  time_breaks <- 1:max(risks$time)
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
    scale_x_continuous(limits = range(time_breaks), breaks = time_breaks) +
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
  risks <- risks[estimand %in% c("EYA", "EY1")]
  time_breaks <- sort(unique(risks$time))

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
    scale_x_continuous(limits = range(time_breaks), breaks = time_breaks) +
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
  text_size <- 16
  weights <- copy(as.data.table(weights))
  weight_cap <- 1 / truncate_threshold
  trunc_cols <- paste0(weight_cols, "_truncated")
  plot_data <- melt(
    weights,
    id.vars = "time",
    measure.vars = list(weight_cols, trunc_cols),
    variable.name = "weight_index",
    value.name = c("weight", "truncated")
  )
  plot_data[, weight_type := weight_cols[as.integer(weight_index)]]
  plot_data[, weight_index := NULL]
  plot_data <- plot_data[is.finite(weight) & weight > 0]
  plot_data[, truncated := as.logical(truncated)]
  plot_data[,
    weight_type := fcase(
      weight_type == "w_C",
      "Censoring",
      weight_type == "w_AC",
      "Treatment +\ncensoring",
      default = weight_type
    )
  ]
  plot_data[,
    weight_type := factor(weight_type, levels = c("Censoring", "Treatment +\ncensoring"))
  ]
  time_levels <- sort(unique(plot_data$time))
  plot_data[, time_label := factor(paste("Year", time), levels = paste("Year", time_levels))]
  x_breaks <- pretty(c(0, weight_cap), n = 5)
  x_breaks <- x_breaks[x_breaks >= 0 & x_breaks <= weight_cap & x_breaks == floor(x_breaks)]

  annotation_data <- plot_data[,
    .(prop_truncated = mean(truncated, na.rm = TRUE)),
    by = .(time_label, weight_type)
  ]
  annotation_data[is.nan(prop_truncated), prop_truncated := NA_real_]
  annotation_data[, label := sprintf("Truncated: %.1f%%", 100 * prop_truncated)]

  plot <- ggplot(plot_data, aes(x = weight)) +
    geom_histogram(
      aes(y = after_stat(density)),
      bins = bins,
      fill = "#0072b5",
      colour = "white",
      linewidth = 0.15
    ) +
    geom_vline(
      xintercept = weight_cap,
      colour = "#B00020",
      linetype = "dashed",
      linewidth = 0.6
    ) +
    geom_text(
      data = annotation_data,
      aes(x = Inf, y = Inf, label = label),
      inherit.aes = FALSE,
      hjust = 1.05,
      vjust = 1.4,
      family = "Times",
      size = text_size / ggplot2::.pt
    ) +
    facet_grid(time_label ~ weight_type, scales = "free_y", switch = "y") +
    scale_x_continuous(
      breaks = x_breaks,
      expand = expansion(mult = c(0.01, 0.03))
    ) +
    scale_y_continuous(
      breaks = scales::breaks_pretty(n = 3),
      expand = expansion(mult = c(0, 0.08))
    ) +
    coord_cartesian(xlim = c(0, weight_cap)) +
    labs(
      x = "Non-zero cumulative weights",
      y = "Density"
    ) +
    theme_bw(base_family = "Times", base_size = text_size) +
    theme(
      text = element_text(family = "Times", size = text_size),
      axis.title = element_text(size = text_size),
      axis.title.x = element_text(margin = margin(t = 8)),
      axis.title.y = element_text(margin = margin(r = 8)),
      axis.text = element_text(colour = "#333333", size = text_size),
      panel.grid.major = element_line(colour = "#E6E6E6", linewidth = 0.25),
      strip.background = element_blank(),
      strip.placement = "outside",
      strip.text = element_text(face = "bold", size = text_size),
      strip.text.y.left = element_text(
        angle = 0,
        hjust = 1,
        lineheight = 0.95,
        margin = margin(r = 6)
      ),
      panel.grid.minor = element_blank(),
      panel.spacing.x = grid::unit(0.35, "lines"),
      panel.spacing.y = grid::unit(0.45, "lines"),
      plot.caption = element_text(size = text_size, hjust = 1, margin = margin(t = 6)),
      plot.margin = margin(8, 12, 8, 12)
    )

  ggsave(
    here("plots", plot_name),
    plot,
    device = "png",
    width = 12,
    height = 15,
    dpi = 320,
    bg = "white"
  )

  plot
}
