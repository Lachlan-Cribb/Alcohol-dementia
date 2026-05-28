pretty_covariate_name <- function(covariate) {
  labels <- c(
    AgeAtRand = "Age",
    Gender = "Sex",
    Edu = "Education",
    SmHisCurrent = "Current smoker",
    BL_SmHisFormer = "Former smoker",
    BL_Alc_Total = "Pre-baseline alcohol intake (g/week)",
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

participant_selection_flow <- function(data) {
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
      step = "Complete baseline",
      criterion = "Complete baseline cognition data",
      keep = \(x) {
        !is.na(x$BL_SDMT) & !is.na(x$BL_HVLT4) & !is.na(x$BL_COWAT) & !is.na(x$BL_MMSE)
      }
    ),
    list(
      step = "Death",
      criterion = "Alive and cognitive impairment free at baseline",
      keep = \(x) {
        !is.na(x$AV1_Death) &
          x$AV1_Death == 0 &
          !is.na(x$AV1_Cind) &
          x$AV1_Cind == 0 &
          x$AV1_Cind_Cens == 0
      }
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

# Baseline demo table
baseline_demo_table <- function(
  data,
  baseline_covariates = c(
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
  ),
  group_by = "AV1_Alc_21"
) {
  # set country to factor with two levels
  data[, Country := ifelse(Country == 1, "Australia", "United States")]

  # Prepare labels
  baseline_covariates <- unique(baseline_covariates)
  table_vars <- unique(c(group_by, baseline_covariates))
  baseline_data <- as.data.frame(data[, table_vars, with = FALSE])

  baseline_data[[group_by]] <- factor(
    baseline_data[[group_by]],
    levels = c(1, 0),
    labels = c(
      "Initiators (<= 21 UK standard drinks/week)",
      "Non-initiators (> 21 UK standard drinks/week)"
    )
  )

  covariate_labels <- setNames(
    lapply(baseline_covariates, pretty_covariate_name),
    baseline_covariates
  )

  tbl_summary(
    data = baseline_data,
    by = all_of(group_by),
    include = all_of(baseline_covariates),
    label = covariate_labels,
    missing = "no"
  )
}

# Missingness summary for baseline and longitudinal covariates
missing_data_table <- function(
  data,
  exposures,
  outcome,
  time_fixed_covs,
  time_varying_covs,
  max_follow_up = 10,
  outcome_data = data,
  id_col = "shared_monash_id"
) {
  visits <- c(1, 3:max_follow_up)

  outcome_vars <- grep(
    paste0("^AV[0-9]+_", outcome, "($|_)"),
    names(outcome_data),
    value = TRUE
  )

  eligible_ids <- outcome_data[, .SD, .SDcols = id_col]

  data <- merge(
    eligible_ids,
    data,
    by = id_col,
    all.x = TRUE,
    sort = FALSE
  )
  data <- merge(
    data,
    outcome_data[, .SD, .SDcols = c(id_col, outcome_vars)],
    by = id_col,
    all.x = TRUE,
    sort = FALSE
  )

  # Baseline covariates: proportion with NA
  bl_missing <- vapply(
    time_fixed_covs,
    function(cov) {
      mean(is.na(data[[cov]]))
    },
    numeric(1)
  )

  # Time-varying covariates: mean visit-specific missingness before censoring
  time_varying_covs <- unique(c(time_varying_covs, exposures))
  tv_missing <- vapply(
    time_varying_covs,
    function(cov) {
      visit_missing <- rep(NA_real_, length(visits))

      for (k in visits) {
        col <- paste0("AV", k, "_", cov)
        cens <- paste0("AV", ifelse(k == 3, 1, k - 1), "_", outcome, "_Cens")

        if (col %in% names(data) && (k == 1 || cens %in% names(data))) {
          attended <- if (k == 1) {
            rep(TRUE, nrow(data))
          } else {
            data[[cens]] == 0 & !is.na(data[[cens]])
          }
          if (any(attended)) {
            visit_missing[visits == k] <- mean(is.na(data[[col]][attended]))
          }
        }
      }

      if (all(is.na(visit_missing))) {
        return(NA_real_)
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
