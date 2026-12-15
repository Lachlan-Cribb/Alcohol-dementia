alcohol_histogram <- function(data, max_follow_up = end_of_follow_up) {
  alc_times <- follow_up_visits(max_follow_up)
  measures <- c("Alc_Total", "Alc_21", "Cind", "Cind_Compete", "Cind_Cens")
  visit_cols <- lapply(measures, function(var) paste0("AV", alc_times, "_", var))

  plot_data <- copy(data)
  plot_data[, row_id := .I]
  plot_data <- melt(
    plot_data,
    id.vars = "row_id",
    measure.vars = visit_cols,
    value.name = measures,
    variable.name = "time_index",
    variable.factor = FALSE
  )
  plot_data[, time := alc_times[as.integer(time_index)]]
  setorder(plot_data, row_id, time)
  plot_data[,
    at_risk := cummin(Cind %in% 0L & Cind_Compete %in% 0L & Cind_Cens %in% 0L) == 1L,
    by = row_id
  ]
  plot_data <- plot_data[at_risk == TRUE]
  plot_data[,
    remains_adherent := cummin(as.integer(!is.na(Alc_21) & Alc_21 == 1)) == 1,
    by = row_id
  ]
  plot_data[, Time := factor(time, levels = alc_times, labels = as.character(alc_times - 1L))]

  # convert alcohol to grams
  plot_data[, Alc_Total := Alc_Total * 10]

  plot_data <- plot_data[!is.na(Alc_Total)]
  # Cap only the display so the boxplots use all observed values.
  upper_limit <- quantile(plot_data$Alc_Total, 0.99)

  overall <- copy(plot_data)
  overall[, sample := "All participants at risk"]
  adherent <- copy(plot_data[remains_adherent == TRUE])
  adherent[, sample := "Remained adherent to ≤ 168 grams alcohol per week"]
  plot_data <- rbindlist(list(overall, adherent), use.names = TRUE)
  plot_data[,
    sample := factor(
      sample,
      levels = c(
        "All participants at risk",
        "Remained adherent to ≤ 168 grams alcohol per week"
      )
    )
  ]

  plot <- ggplot(
    plot_data,
    aes(x = Time, y = Alc_Total, fill = sample)
  ) +
    geom_boxplot(alpha = 0.6, position = position_dodge2(width = 0.75, preserve = "single")) +
    coord_cartesian(ylim = c(NA, upper_limit), expand = c(top = FALSE)) +
    bayesplot::theme_default() +
    scale_fill_manual(values = c("#4D4D4D", "#0072b5")) +
    labs(
      y = "Alcohol intake (grams per week)",
      x = "Years since time zero",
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

plot_alcohol_adherence <- function(data, max_follow_up) {
  visits <- follow_up_visits(max_follow_up)
  in_follow_up <- rep(TRUE, nrow(data))
  sustained <- rep(TRUE, nrow(data))
  summaries <- vector("list", length(visits))

  for (i in seq_along(visits)) {
    prefix <- paste0("AV", visits[i], "_")
    adherent <- data[[paste0(prefix, "Alc_21")]] == 1L
    in_follow_up <- in_follow_up &
      data[[paste0(prefix, "Cind")]] %in% 0L &
      data[[paste0(prefix, "Cind_Compete")]] %in% 0L &
      data[[paste0(prefix, "Cind_Cens")]] %in% 0L &
      !is.na(adherent)
    sustained <- sustained & adherent
    summaries[[i]] <- data.table(
      year = visits[i] - 1L,
      n = sum(in_follow_up),
      current = mean(adherent[in_follow_up]),
      sustained = mean(sustained[in_follow_up])
    )
  }

  by_visit <- rbindlist(summaries)
  plot_data <- melt(by_visit, id.vars = c("year", "n"), variable.name = "measure")
  measure_labels <- c(
    current = "≤168 g of alcohol per week at this visit",
    sustained = "≤168 g of alcohol per week at every visit up to and including this one"
  )
  ggplot(plot_data, aes(year, value, colour = measure, linetype = measure)) +
    geom_line(linewidth = 0.9) +
    geom_point(size = 2.6) +
    scale_colour_manual(
      values = c(current = "#4D4D4D", sustained = "#0072B5"),
      labels = measure_labels
    ) +
    scale_linetype_manual(
      values = c(current = "dashed", sustained = "solid"),
      labels = measure_labels
    ) +
    scale_x_continuous(
      breaks = by_visit$year,
      labels = sprintf("%d\n(%s)", by_visit$year, format(by_visit$n, big.mark = ",", trim = TRUE))
    ) +
    scale_y_continuous(limits = c(0, 1), labels = scales::label_percent()) +
    labs(
      x = "Years since time zero (n at-risk)",
      y = "Proportion adherent",
      colour = NULL,
      linetype = NULL
    ) +
    theme_bw(base_size = 14) +
    theme(
      legend.position = "top",
      legend.direction = "vertical",
      legend.justification = "left",
      panel.grid.minor = element_blank(),
      panel.grid.major.x = element_blank()
    )
}

plot_incomplete_cognitive_data <- function(cohort, unimputed_data, max_follow_up) {
  visits <- follow_up_visits(max_follow_up)
  tests <- c("MMSE", "SDMT", "COWAT", "HVLT4")
  scores <- unimputed_data[cohort[, .(shared_monash_id)], on = "shared_monash_id"]
  by_visit <- rbindlist(lapply(visits, function(k) {
    at_risk <- if (k == 1L) {
      rep(TRUE, nrow(cohort))
    } else {
      previous <- paste0("AV", prev_visit(k), "_")
      cohort[[paste0(previous, "Cind")]] %in%
        0L &
        cohort[[paste0(previous, "Cind_Compete")]] %in% 0L &
        cohort[[paste0(previous, "Cind_Cens")]] %in% 0L
    }
    test_cols <- paste0("AV", k, "_", tests)
    data.table(
      AV1_Alc_21 = cohort$AV1_Alc_21[at_risk],
      n_missing = rowSums(is.na(scores[at_risk, ..test_cols]))
    )[,
      .(
        year = k - 1L,
        all_missing = mean(n_missing == length(tests)),
        any_missing = mean(n_missing > 0L)
      ),
      by = AV1_Alc_21
    ]
  }))
  by_visit[,
    intake := factor(
      AV1_Alc_21,
      levels = c(1, 0),
      labels = c("≤168 g/week", ">168 g/week")
    )
  ]

  plot_data <- melt(
    by_visit,
    id.vars = c("year", "intake"),
    measure.vars = c("all_missing", "any_missing"),
    variable.name = "pattern",
    value.name = "proportion"
  )
  pattern_labels <- c(
    all_missing = "All four cognitive tests missing",
    any_missing = "At least one cognitive test missing"
  )
  ggplot(plot_data, aes(year, proportion, colour = intake, shape = intake)) +
    geom_line(linewidth = 0.9) +
    geom_point(size = 2.8) +
    facet_wrap(~pattern, ncol = 1, labeller = as_labeller(pattern_labels)) +
    scale_colour_manual(values = c("#0072B2", "#D55E00")) +
    scale_x_continuous(breaks = visits - 1L) +
    scale_y_continuous(limits = c(0, 1), labels = scales::label_percent()) +
    labs(
      x = "Years since time zero",
      y = "Participants at risk before visit (%)",
      colour = "Baseline alcohol intake",
      shape = "Baseline alcohol intake"
    ) +
    theme_bw(base_size = 14) +
    theme(
      legend.position = "top",
      legend.justification = "left",
      panel.grid.minor = element_blank(),
      panel.grid.major.x = element_blank()
    )
}

plot_risks <- function(
  risk_estimates,
  plot_name,
  ymax = 35,
  intervention_label = "≤ 168 grams alcohol per week"
) {
  risk_estimates <- copy(risk_estimates)
  setnames(risk_estimates, c("conf.low", "conf.high"), c("lower", "upper"))
  risk_estimates <- risk_estimates[, .SD, .SDcols = unique(names(risk_estimates))]
  risk_estimates <- risk_estimates[, !"method"]
  risks <- risk_estimates
  risks <- risks[estimand %in% c("EYA", "EY1")]

  # set <0 CI limits to 0
  risks <- risks[, lower := ifelse(lower < 0, 0, lower)]

  # Real-data estimates use decision-visit labels: AV1 predicts AV3 because
  # AV2 is omitted. That first outcome is two years after the AV1 baseline.
  risks[time == 1, time := 2]
  baseline <- copy(risks[time == 2])
  baseline[, `:=`(time = 0, estimate = 0, lower = 0, upper = 0)]
  risks <- rbindlist(list(baseline, risks))
  time_breaks <- 0:max(risks$time)
  # set labels
  risks[,
    strategy := fcase(
      estimand == "EY1",
      intervention_label,
      default = "No intervention"
    )
  ]
  risks[,
    strategy := factor(
      strategy,
      levels = c(
        "No intervention",
        intervention_label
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
    scale_y_continuous(limits = c(0, ymax), breaks = seq(0, ymax, by = 5)) +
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
  # AV1 decisions predict AV3 outcomes, two years after the AV1 baseline.
  risks[time == 1, time := 2]
  baseline <- copy(risks[time == 2])
  baseline[, `:=`(time = 0, estimate = 0)]
  risks <- rbindlist(list(baseline, risks))
  time_breaks <- 0:max(risks$time)

  # set method labels
  risks[, Estimator := ifelse(method == "smoothed_ice", "ICE", "TMLE")]
  # treatment labels
  risks[,
    strategy := fcase(
      exposure == "Alc_21" & estimand == "EY1",
      "≤ 168 grams alcohol per week",
      default = "No intervention"
    )
  ]
  risks[,
    strategy := factor(
      strategy,
      levels = c(
        "No intervention",
        "≤ 168 grams alcohol per week"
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
