covariates_by_visit <- function(cohort, variables, max_follow_up) {
  visits <- follow_up_visits(max_follow_up)
  groups <- c("≤21 UK units/week at baseline" = 1L, ">21 UK units/week at baseline" = 0L)
  digits <- c(BMI = 1L, Frailty_DAI50 = 2L, life_score = 2L, MCS = 1L, PCS = 1L)
  precision <- fcoalesce(unname(digits[variables]), 0L)

  rbindlist(lapply(names(groups), function(label) {
    at_risk <- cohort$AV1_Alc_21 %in% groups[[label]]
    panel <- data.table(group = label, variable = c("n", variables))
    for (k in visits) {
      visit <- paste("Visit", k)
      prefix <- paste0("AV", k, "_")
      at_risk <- at_risk &
        cohort[[paste0(prefix, "Cind")]] %in% 0L &
        cohort[[paste0(prefix, "Cind_Compete")]] %in% 0L &
        cohort[[paste0(prefix, "Cind_Cens")]] %in% 0L
      cols <- paste0(prefix, variables)
      values <- cohort[at_risk, .SD, .SDcols = cols]
      summaries <- mapply(format_continuous_summary, values, precision, USE.NAMES = FALSE)
      panel[, (visit) := c(format_participant_count(nrow(values)), summaries)]
    }
    panel
  }))
}

export_covariates_by_visit_docx <- function(
  summary,
  file = "manuscript/appendix/covariates_by_visit.docx"
) {
  labels <- c(
    n = "Participants at risk",
    SBP_Mean = "Systolic BP (mmHg)",
    BMI = "BMI (kg/m²)",
    eGFR_CKD = "eGFR (mL/min/1.73 m²)",
    MMSE = "Modified Mini-Mental State",
    COWAT = "Oral word fluency",
    HVLT4 = "Delayed verbal recall",
    SDMT = "Symbol Digit Modalities Test",
    life_score = "LIFE questionnaire score"
  )
  rows <- copy(summary)
  rows[,
    Covariate := fcoalesce(
      unname(labels[variable]),
      vapply(variable, pretty_covariate_name, character(1), USE.NAMES = FALSE)
    )
  ]
  rows[, variable := NULL]
  setcolorder(rows, c("group", "Covariate"))
  visit_cols <- setdiff(names(rows), c("group", "Covariate"))
  rows[,
    (visit_cols) := lapply(.SD, sub, pattern = ", ", replacement = ",\u00a0", fixed = TRUE),
    .SDcols = visit_cols
  ]

  table <- gt(rows, groupname_col = "group") |>
    tab_header("Time-varying covariates by baseline alcohol intake and annual visit") |>
    cols_align("center", starts_with("Visit")) |>
    tab_style(cell_text(size = 16), cells_body()) |>
    tab_style(cell_text(weight = "bold"), cells_body(rows = Covariate == "Participants at risk")) |>
    tab_style(list(cell_text(weight = "bold"), cell_fill("#E9EFF2")), cells_row_groups()) |>
    tab_options(table_body.vlines.color = "white", table_body.hlines.color = "#E4E8EA") |>
    tab_source_note(paste(
      "Values are median (Q1, Q3) in the first imputed dataset. Binary indicators use 1 for yes",
      "and 0 for no. Visit 1 is baseline. Each column includes participants who remained",
      "uncensored, alive and free of cognitive impairment through that visit."
    ))
  # Word column widths and page geometry are specified in twentieths of a point.
  n_visits <- length(visit_cols)
  widths <- c(2320L, rep(floor((10750L - 2320L) / n_visits), n_visits))
  grid <- paste0(
    "<w:tblGrid>",
    paste0('<w:gridCol w:w="', widths, '"/>', collapse = ""),
    "</w:tblGrid>"
  )
  word_table <- sub(
    "</w:tblPr>",
    paste0('<w:tblLayout w:type="fixed"/></w:tblPr>', grid),
    as_word(table, autonum = FALSE),
    fixed = TRUE
  )
  markdown <- tempfile(fileext = ".md")
  template <- tempfile(fileext = ".xml")
  writeLines(c("```{=openxml}", word_table, "```"), markdown)
  writeLines(
    c(
      '<w:document xmlns:w="http://schemas.openxmlformats.org/wordprocessingml/2006/main">',
      '<w:body>$body$<w:sectPr><w:pgSz w:w="11906" w:h="16838"/>',
      '<w:pgMar w:top="720" w:bottom="720" w:left="576" w:right="576"/>',
      '</w:sectPr></w:body></w:document>'
    ),
    template
  )
  dir.create(dirname(file), recursive = TRUE, showWarnings = FALSE)
  rmarkdown::pandoc_convert(
    markdown,
    to = "docx",
    output = file,
    wd = getwd(),
    options = paste0("--template=", template)
  )
  file
}
