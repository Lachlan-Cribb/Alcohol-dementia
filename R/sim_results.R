sim_summary <- function(estimates, true_risk) {
  max_time <- max(estimates$time)
  true_risk <- melt(
    true_risk,
    measure.vars = c("EY1", "EYA", "RR", "RD"),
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
      coverage = mean(conf.high > mean(true) & conf.low < mean(true))
    ),
    by = c("method", "estimand")
  ]
  setorder(results, method)
  list(results = results, plot = plot)
}

make_sim_results_table <- function(
  sim_results,
  file = "manuscript/appendix/simulation_results.tex"
) {
  results <- if (is.list(sim_results) && "results" %in% names(sim_results)) {
    sim_results$results
  } else {
    sim_results
  }

  results <- as.data.table(copy(results))
  required_cols <- c("method", "estimand", "percent_bias", "mse", "coverage")
  missing_cols <- setdiff(required_cols, names(results))
  if (length(missing_cols) > 0) {
    stop(
      sprintf(
        "Simulation results are missing required columns: %s",
        paste(missing_cols, collapse = ", ")
      ),
      call. = FALSE
    )
  }
  results[, `:=`(method = as.character(method), estimand = as.character(estimand))]

  method_labels <- c(
    ipw = "Time smoothed IPW",
    smoothed_ice = "Time smoothed ICE",
    smoothed_tmle = "Time smoothed LTMLE",
    smoothed_tmle_SL = "Time smoothed LTMLE with superlearning",
    tmle_SL = "Time stratified LTMLE with superlearning"
  )
  estimand_labels <- c(EY1 = "EY1", EYA = "EYA")
  escape_latex <- if (exists("latex_escape", mode = "function")) {
    latex_escape
  } else {
    function(x) {
      x <- as.character(x)
      x <- gsub("\\\\", "\\\\textbackslash{}", x)
      x <- gsub("([#$%&_{}])", "\\\\\\1", x, perl = TRUE)
      x <- gsub("~", "\\\\textasciitilde{}", x, fixed = TRUE)
      x <- gsub("\\^", "\\\\textasciicircum{}", x)
      x
    }
  }

  tbl <- results[estimand %in% names(estimand_labels)]
  if (nrow(tbl) == 0) {
    stop("Simulation results do not contain EY1 or EYA estimands.", call. = FALSE)
  }

  tbl[, method_order := match(method, names(method_labels))]
  tbl[is.na(method_order), method_order := length(method_labels) + .I]
  tbl[, estimand_order := match(estimand, names(estimand_labels))]
  setorder(tbl, method_order, estimand_order)

  tbl[,
    `:=`(
      Method = fifelse(method %in% names(method_labels), method_labels[method], method),
      Estimand = estimand_labels[estimand],
      `Percent bias` = sprintf("%.1f\\%%", percent_bias),
      RMSE = sprintf("%.4f", sqrt(mse)),
      Coverage = sprintf("%.1f\\%%", 100 * coverage)
    )
  ]
  tbl <- tbl[, .(Method, Estimand, `Percent bias`, RMSE, Coverage)]

  lines <- c(
    "\\begin{tabular}{@{}llrrr@{}}",
    "\\toprule",
    "Method & Estimand & Percent bias & RMSE & Coverage \\\\",
    "\\midrule",
    sprintf(
      "%s & %s & %s & %s & %s \\\\",
      escape_latex(tbl$Method),
      escape_latex(tbl$Estimand),
      tbl$`Percent bias`,
      tbl$RMSE,
      tbl$Coverage
    ),
    "\\bottomrule",
    "\\end{tabular}"
  )

  dir.create(dirname(file), recursive = TRUE, showWarnings = FALSE)
  writeLines(lines, file)

  invisible(tbl)
}
