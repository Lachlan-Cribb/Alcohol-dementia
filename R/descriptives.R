pretty_covariate_name <- function(covariate) {
  labels <- c(
    AgeAtRand = "Age",
    Gender = "Sex",
    Edu = "Education",
    SmHisCurrent = "Current smoker",
    BL_SmHisFormer = "Former smoker",
    BL_Alc_Total = "Pre-baseline alcohol intake (UK units/week)",
    Pt_Cr = "Country",
    Glc_mmolL = "Glucose (mmol/L)",
    BL_LDL_mmolL = "LDL (mmol/L)",
    BL_SES = "Socioeconomic status",
    BL_Parent_Dementia = "Parental dementia history",
    Cancer = "Cancer",
    CVD_protocol = "Cardiovascular disease",
    Diabetes = "Diabetes",
    Live_Alone = "Lives alone",
    SmkStatus = "Current smoker",
    NMeds = "Number of medications",
    SBP_Mean = "Systolic blood pressure",
    BMI = "Body mass index",
    eGFR_CKD = "Estimated glomerular filtration rate",
    MMSE = "Modified Mini-Mental State Examination",
    COWAT = "Controlled Oral Word Association Test",
    HVLT4 = "Hopkins Verbal Learning Test-Revised",
    SDMT = "Symbol Digit Modalities Test",
    CesdOverall = "CES-D score",
    Frailty_DAI50 = "Frailty index",
    life_score = "Life-space score",
    MCS = "SF-12 mental component score",
    PCS = "SF-12 physical component score",
    Alc_21 = "Alcohol intake $\\leq$ 168 g/week"
  )

  label <- unname(labels[covariate])
  if (is.na(label)) {
    covariate <- sub("^(BL|AV[0-9]+)_", "", covariate)
    label <- unname(labels[covariate])
  }

  if (is.na(label)) {
    return(gsub("_", " ", covariate, fixed = TRUE))
  }

  label
}

participant_selection_flow <- function(data, final_eligible_ids) {
  criteria <- list(
    list(
      step = "Source cohort",
      criterion = "ASPREE participants",
      keep = \(x) rep(TRUE, nrow(x))
    ),
    list(
      step = "Current drinker",
      criterion = "Current drinker",
      keep = \(x) !is.na(x$BL_Alc) & x$BL_Alc == 1
    ),
    list(
      step = "Alcohol intake",
      criterion = "Pre-baseline alcohol intake > 168 g/week",
      keep = \(x) !is.na(x$BL_Alc_Total) & x$BL_Alc_Total > 16.8
    ),
    list(
      step = "Age",
      criterion = "Baseline age <= 80 years",
      keep = \(x) !is.na(x$AgeAtRand) & x$AgeAtRand <= 80
    ),
    list(
      step = "Death",
      criterion = "Alive at baseline",
      keep = \(x) {
        !is.na(x$AV1_Death) &
          x$AV1_Death == 0
      }
    ),
    list(
      step = "Cognitive impairment",
      criterion = "No cognitive impairment at baseline",
      keep = \(x) x$shared_monash_id %in% final_eligible_ids
    )
  )

  current <- rep(TRUE, nrow(data))
  total <- length(current)
  flow <- vector("list", length(criteria))

  for (i in seq_along(criteria)) {
    criterion_keep <- criteria[[i]]$keep(data)

    if (!is.logical(criterion_keep) || length(criterion_keep) != total) {
      stop("Eligibility criterion did not return one logical value per row.", call. = FALSE)
    }

    retained <- current & criterion_keep
    n_start <- sum(current)
    n_remaining <- sum(retained)

    flow[[i]] <- data.table(
      order = i,
      step = criteria[[i]]$step,
      criterion = criteria[[i]]$criterion,
      n_start = n_start,
      n_removed = n_start - n_remaining,
      n_remaining = n_remaining
    )

    current <- retained
  }

  flow <- rbindlist(flow)
  flow[, prop_removed := n_removed / n_start]
  flow[n_start == 0, prop_removed := NA_real_]
  flow[, prop_remaining := if (total > 0) n_remaining / total else NA_real_]
  flow
}

latex_escape <- function(x) {
  x <- as.character(x)
  x <- gsub("\\\\", "\\\\textbackslash{}", x)
  x <- gsub("([#$%&_{}])", "\\\\\\1", x, perl = TRUE)
  x <- gsub("~", "\\\\textasciitilde{}", x, fixed = TRUE)
  x <- gsub("\\^", "\\\\textasciicircum{}", x)
  x <- gsub("<=", "$\\leq$", x, fixed = TRUE)
  x <- gsub(">=", "$\\geq$", x, fixed = TRUE)
  x <- gsub("<", "$<$", x, fixed = TRUE)
  x <- gsub(">", "$>$", x, fixed = TRUE)
  x
}

format_participant_count <- function(n) {
  format(as.integer(n), big.mark = ",", scientific = FALSE, trim = TRUE)
}

export_participant_selection_flow_diagram <- function(
  flow_table,
  file = "manuscript/appendix/participant_selection_flow.tex"
) {
  tbl <- as.data.table(copy(flow_table))
  required_cols <- c("order", "criterion", "n_remaining")
  missing_cols <- setdiff(required_cols, names(tbl))
  if (length(missing_cols) > 0) {
    stop(
      sprintf(
        "Selection flow table is missing required columns: %s",
        paste(missing_cols, collapse = ", ")
      ),
      call. = FALSE
    )
  }

  setorder(tbl, order)

  if (nrow(tbl) == 0) {
    stop("Selection flow table is empty.", call. = FALSE)
  }

  labels <- sprintf(
    "%s\\\\{}n = %s",
    latex_escape(tbl$criterion),
    format_participant_count(tbl$n_remaining)
  )

  node_lines <- c(
    sprintf("  \\node[flowbox] (main1) {%s};", labels[1])
  )
  arrow_lines <- character()

  for (i in seq.int(2L, nrow(tbl))) {
    node_lines <- c(
      node_lines,
      sprintf("  \\node[flowbox, below=1.15cm of main%s] (main%s) {%s};", i - 1L, i, labels[i])
    )

    arrow_lines <- c(
      arrow_lines,
      sprintf("  \\draw[arrow] (main%s) -- (main%s);", i - 1L, i)
    )
  }

  lines <- c(
    "\\begin{figure}[htbp]",
    "  \\centering",
    "  \\begin{tikzpicture}[",
    "    node distance=1.15cm,",
    "    flowbox/.style={draw, rectangle, align=center, rounded corners=1pt, text width=7cm, minimum height=1.05cm, font=\\small},",
    "    arrow/.style={-Latex, thick}",
    "  ]",
    node_lines,
    arrow_lines,
    "  \\end{tikzpicture}",
    "  \\label{fig:figure-A2}",
    "\\end{figure}"
  )

  dir.create(dirname(file), recursive = TRUE, showWarnings = FALSE)
  writeLines(lines, file)

  invisible(file)
}

format_percent <- function(p) {
  if (is.na(p)) {
    return("")
  }

  if (p == 0) {
    "0\\%"
  } else if (p < 10) {
    sprintf("%.1f\\%%", p)
  } else {
    sprintf("%.0f\\%%", p)
  }
}

format_count_percent <- function(x, value = 1L) {
  observed <- !is.na(x)
  denominator <- sum(observed)

  if (denominator == 0) {
    return("")
  }

  n <- sum(x[observed] == value)
  sprintf(
    "%s (%s)",
    format_participant_count(n),
    format_percent(100 * n / denominator)
  )
}

format_continuous_summary <- function(x, digits = 1L) {
  x <- x[!is.na(x)]

  if (length(x) == 0) {
    return("")
  }

  values <- quantile(
    x,
    probs = c(0.5, 0.25, 0.75),
    names = FALSE
  )

  sprintf(
    "%s (%s, %s)",
    format_number(values[1], digits),
    format_number(values[2], digits),
    format_number(values[3], digits)
  )
}

format_number <- function(x, digits = 1L) {
  formatC(
    x,
    format = "f",
    digits = digits,
    big.mark = ","
  )
}

format_baseline_category <- function(x, levels, labels) {
  rows <- vector("list", length(levels))

  for (i in seq_along(levels)) {
    rows[[i]] <- list(
      label = paste0("\\quad ", labels[i]),
      initiators = format_count_percent(x$initiators, levels[i]),
      non_initiators = format_count_percent(x$non_initiators, levels[i])
    )
  }

  rows
}

baseline_demo_rows <- function(data, group_by = "AV1_Alc_21") {
  data <- as.data.table(copy(data))

  required_cols <- c(
    group_by,
    "AgeAtRand",
    "Gender",
    "Edu",
    "Country",
    "BL_Alc_Total",
    "BL_SmHisFormer",
    "AV1_SmkStatus",
    "AV1_Diabetes",
    "AV1_Glc_mmolL",
    "AV1_SBP_Mean",
    "AV1_eGFR_CKD",
    "AV1_BMI",
    "AV1_CesdOverall",
    "AV1_MMSE",
    "AV1_Frailty_DAI50"
  )

  # scale alcohol to UK units
  data[, BL_Alc_Total := BL_Alc_Total * (5 / 4)]

  groups <- list(
    initiators = data[!is.na(get(group_by)) & get(group_by) == 1],
    non_initiators = data[!is.na(get(group_by)) & get(group_by) == 0]
  )

  row <- function(label, initiators = "", non_initiators = "") {
    list(label = label, initiators = initiators, non_initiators = non_initiators)
  }

  continuous <- function(label, variable, digits) {
    row(
      label,
      format_continuous_summary(groups$initiators[[variable]], digits),
      format_continuous_summary(groups$non_initiators[[variable]], digits)
    )
  }

  binary <- function(label, variable) {
    row(
      label,
      format_count_percent(groups$initiators[[variable]]),
      format_count_percent(groups$non_initiators[[variable]])
    )
  }

  categorical <- function(label, variable, levels, labels) {
    c(
      list(row(label)),
      format_baseline_category(
        list(
          initiators = groups$initiators[[variable]],
          non_initiators = groups$non_initiators[[variable]]
        ),
        levels,
        labels
      )
    )
  }

  c(
    list(continuous("Age", "AgeAtRand", 2L)),
    categorical("Sex", "Gender", c(1L, 2L), c("Men", "Women")),
    categorical(
      "Education (years)",
      "Edu",
      1:6,
      c("$<$9", "9-11", "12", "13-15", "16", "17-21")
    ),
    categorical("Country", "Country", c(1L, 2L), c("Australia", "United States")),
    list(
      continuous("Pre-baseline alcohol intake (UK units)", "BL_Alc_Total", 0L),
      binary("Former smoker", "BL_SmHisFormer"),
      binary("Current smoker", "AV1_SmkStatus"),
      binary("Diabetes", "AV1_Diabetes"),
      continuous("Glucose (mmol/L)", "AV1_Glc_mmolL", 2L),
      continuous("Systolic blood pressure (mmHg)", "AV1_SBP_Mean", 0L),
      continuous("Estimated glomerular filtration rate", "AV1_eGFR_CKD", 0L),
      continuous("Body mass index", "AV1_BMI", 1L),
      continuous("CES-D score", "AV1_CesdOverall", 1L),
      continuous("Mini-Mental State Examination", "AV1_MMSE", 0L),
      continuous("Frailty index", "AV1_Frailty_DAI50", 2L)
    )
  )
}

# Baseline demo table
baseline_demo_table <- function(
  data,
  file = "manuscript/baseline_demos.tex",
  group_by = "AV1_Alc_21"
) {
  data <- as.data.table(copy(data))
  n_initiators <- sum(data[[group_by]] == 1, na.rm = TRUE)
  n_non_initiators <- sum(data[[group_by]] == 0, na.rm = TRUE)
  rows <- baseline_demo_rows(data, group_by = group_by)

  table_rows <- vapply(
    rows,
    function(x) {
      sprintf(
        "        %-36s & %-20s & %-20s \\\\",
        x$label,
        x$initiators,
        x$non_initiators
      )
    },
    character(1)
  )

  lines <- c(
    "\\begin{table}[t]",
    "    \\captionsetup{justification=raggedright,singlelinecheck=false}",
    "    \\caption{Baseline characteristics}",
    "    \\small",
    "    \\setlength{\\tabcolsep}{3pt}",
    "    \\begin{tabular}{@{}p{0.38\\linewidth}p{0.29\\linewidth}p{0.29\\linewidth}@{}}",
    "        \\toprule",
    "        \\textbf{Characteristic}              &",
    "        \\textbf{Initiators\\textsuperscript{\\textit{1}}}\\newline",
    sprintf(
      "        N = %s                              &",
      format_participant_count(n_initiators)
    ),
    "        \\textbf{Non-initiators\\textsuperscript{\\textit{2}}}\\newline",
    sprintf(
      "        N = %s                                                                            \\\\",
      format_participant_count(n_non_initiators)
    ),
    "        \\midrule\\addlinespace[2.5pt]",
    table_rows,
    "        \\bottomrule",
    "    \\end{tabular}",
    "    \\begin{minipage}{\\linewidth}",
    "        Median (Q1, Q3); n (\\%); \\textsuperscript{\\textit{1}} $\\leq$21 UK standard drinks/week at time zero; \\textsuperscript{\\textit{2}} >21 UK standard drinks/week at time zero. Summary measures were computed from the first imputed dataset as there was very little variation across imputations.",
    "",
    "    \\end{minipage}",
    "\\end{table}"
  )

  dir.create(dirname(file), recursive = TRUE, showWarnings = FALSE)
  writeLines(lines, file)

  invisible(file)
}

# Missingness summary for baseline and longitudinal covariates
missing_data_table <- function(
  data,
  unimputed_data,
  exposures,
  outcome,
  time_fixed_covs,
  time_varying_covs,
  max_follow_up,
  id_col = "shared_monash_id"
) {
  visits <- c(1, 3:max_follow_up)

  # Add in BL alcohol total (same missingness as raw alcohol vars)
  unimputed_data[, BL_Alc_Total := BL_AlcNo]

  # Baseline covariates: proportion with NA
  bl_missing <- vapply(
    time_fixed_covs,
    function(cov) {
      subset <- merge(
        data[, .SD, .SDcols = setdiff(names(data), cov)],
        unimputed_data[, .SD, .SDcols = c(cov, id_col)],
        all.x = TRUE,
        by = id_col
      )
      mean(is.na(subset[[cov]]))
    },
    numeric(1)
  )

  # Time-varying covariates: mean visit-specific missingness among those still at risk
  time_varying_covs <- unique(c(time_varying_covs, exposures))
  tv_missing <- vapply(
    time_varying_covs,
    function(cov) {
      visit_missing <- rep(NA_real_, length(visits))

      for (k in visits) {
        col <- paste0("AV", k, "_", cov)
        death <- paste0("AV", k, "_Death")
        event <- paste0("AV", k, "_", outcome)
        cens <- paste0("AV", k, "_", outcome, "_Cens")

        at_risk <- data[get(death) %in% 0L & get(event) %in% 0L & get(cens) %in% 0L]
        subset <- merge(
          at_risk[, .SD, .SDcols = setdiff(names(at_risk), col)],
          unimputed_data[, .SD, .SDcols = c(col, id_col)],
          all.x = TRUE,
          by = id_col
        )
        visit_missing[visits == k] <- mean(is.na(subset[[col]]))
      }

      mean(visit_missing, na.rm = TRUE)
    },
    numeric(1)
  )

  data.table(
    covariate = c(time_fixed_covs, time_varying_covs),
    prop_missing = c(bl_missing, tv_missing)
  )
}

# Cind_Cens stays zero after an observed outcome or competing death.
follow_up_by_visit <- function(cohort, max_follow_up) {
  format_medians <- function(n, pct) {
    sprintf("%d (%.1f%%)", ceiling(median(n)), round(median(pct), 1))
  }

  rbindlist(lapply(follow_up_visits(max_follow_up), function(k) {
    visit <- paste0("AV", k)
    rates <- cohort[,
      .(n = sum(.SD[[1]] == 0L), pct = 100 * mean(.SD[[1]] == 0L)),
      by = .(tar_batch, AV1_Alc_21),
      .SDcols = paste0(visit, "_Cind_Cens")
    ]
    data.table(
      visit = visit,
      `Initiators, n (%)` = rates[AV1_Alc_21 == 1L, format_medians(n, pct)],
      `Non-initiators, n (%)` = rates[AV1_Alc_21 == 0L, format_medians(n, pct)]
    )
  }))
}

# Visit-specific missingness before imputation in the primary outcome risk set.
missing_data_by_visit <- function(cohort, data, variables, max_follow_up) {
  data <- data[cohort[, .(shared_monash_id)], on = "shared_monash_id"]
  result <- data.table(variable = variables)
  visits <- follow_up_visits(max_follow_up)
  at_risk <- rep(TRUE, nrow(cohort))

  for (k in visits) {
    visit <- paste0("AV", k)
    prefix <- paste0(visit, "_")
    cols <- paste0(prefix, variables)
    available <- cols %in% names(data)
    # NA denotes a variable outside its visit schedule or an empty risk set.
    proportions <- rep(NA_real_, length(variables))
    if (any(at_risk)) {
      proportions[available] <- vapply(
        data[at_risk, .SD, .SDcols = cols[available]],
        function(x) mean(is.na(x)),
        numeric(1)
      )
    }
    result[, (visit) := round(100 * proportions, 2)]

    at_risk <- at_risk & cohort[[paste0(prefix, "Cind")]] %in% 0L &
      cohort[[paste0(prefix, "Cind_Compete")]] %in% 0L &
      cohort[[paste0(prefix, "Cind_Cens")]] %in% 0L
  }
  result[]
}

export_missing_by_visit_docx <- function(
  missing_table,
  file = "manuscript/appendix/missing_summary_by_visit.docx"
) {
  table <- gt(missing_table) |>
    tab_header(title = "Missing exposure and covariate data by annual visit") |>
    cols_label(variable = "Variable") |>
    fmt_percent(columns = starts_with("AV"), decimals = 2, scale_values = FALSE) |>
    sub_missing(columns = starts_with("AV"), missing_text = "—") |>
    tab_source_note(
      "Percent missing among participants at risk for cognitive impairment at the start of each visit."
    )

  dir.create(dirname(file), recursive = TRUE, showWarnings = FALSE)
  gtsave(table, filename = file)
  file
}

export_missing_table <- function(
  missing_table,
  file = "manuscript/appendix/missing_summary.tex",
  time_fixed_covariate_names = time_fixed_covariates,
  time_varying_covariate_names = time_varying_covariates,
  exposure_names = exposures
) {
  tbl <- as.data.table(copy(missing_table))
  time_varying_covariate_names <- unique(c(time_varying_covariate_names, exposure_names))
  covariate_order <- c(time_fixed_covariate_names, time_varying_covariate_names)

  tbl[, covariate_raw := covariate]
  tbl[,
    covariate_group := ifelse(
      covariate_raw %in% time_fixed_covariate_names,
      "Time-fixed covariates",
      "Time-varying covariates"
    )
  ]
  tbl[, order := match(covariate_raw, covariate_order)]
  setorder(tbl, covariate_group, order)

  tbl[, covariate := vapply(covariate_raw, pretty_covariate_name, character(1))]
  tbl[, prop_missing := sprintf("%.1f\\%%", 100 * prop_missing)]

  lines <- c(
    "\\begin{tabular}{@{}p{0.72\\linewidth}r@{}}",
    "\\toprule",
    "Covariate & Proportion missing \\\\",
    "\\midrule"
  )

  groups <- unique(tbl$covariate_group)

  for (i in seq_along(groups)) {
    group <- groups[[i]]
    group_rows <- tbl[covariate_group == group]

    lines <- c(
      lines,
      sprintf("\\multicolumn{2}{@{}l}{\\textit{%s}} \\\\", group),
      sprintf("%s & %s \\\\", group_rows$covariate, group_rows$prop_missing)
    )

    if (i < length(groups)) {
      lines <- c(lines, "\\addlinespace")
    }
  }

  lines <- c(lines, "\\bottomrule", "\\end{tabular}")

  dir.create(dirname(file), recursive = TRUE, showWarnings = FALSE)
  writeLines(lines, file)

  invisible(file)
}
