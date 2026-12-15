covariates_by_visit <- function(cohort, variables, max_follow_up) {
  visits <- follow_up_visits(max_follow_up)
  groups <- c("≤21 UK units/week at baseline" = 1L, ">21 UK units/week at baseline" = 0L)
  digits <- c(BMI = 1L, Frailty_DAI50 = 2L, life_score = 2L, MCS = 1L, PCS = 1L)
  precision <- fcoalesce(unname(digits[variables]), 0L)

  summarise_covariate <- function(x, variable, digits) {
    if (variable %in% binary_time_varying_covariates) {
      # Restrict denominators to yes/no responses (smoking status also has code 9).
      sub("\\%", "%", format_count_percent(x[x %in% 0:1]), fixed = TRUE)
    } else {
      format_continuous_summary(x, digits)
    }
  }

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
      summaries <- mapply(summarise_covariate, values, variables, precision, USE.NAMES = FALSE)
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

  title <- "Time-varying covariates by baseline alcohol intake and annual visit"
  panels <- vapply(
    unique(rows$group),
    function(label) {
      panel <- rows[group == label, !"group"]
      table <- knitr::kable(panel, format = "pipe", align = NULL)
      paste(c(sub("^>", "&gt;", label), "", table), collapse = "\n")
    },
    character(1)
  )
  note <- paste(
    "Binary variables show n (%) among participants with a yes or no response.",
    "Continuous variables show the median (Q1, Q3).",
    "Values are from the first imputed dataset. Visit 1 is baseline.",
    "Each visit includes participants who remained uncensored, alive and free of",
    "cognitive impairment through that visit."
  )

  # Keep each group on its own A4 page using the default Word table style.
  page_break <- '```{=openxml}\n<w:p><w:r><w:br w:type="page"/></w:r></w:p>\n```'
  markdown <- tempfile(fileext = ".md")
  writeLines(c(title, "", panels[1], "", page_break, "", panels[2], "", note), markdown)
  template <- tempfile(fileext = ".xml")
  writeLines(
    c(
      '<w:document xmlns:w="http://schemas.openxmlformats.org/wordprocessingml/2006/main">',
      '<w:body>$body$<w:sectPr><w:pgSz w:w="11906" w:h="16838"/>',
      '<w:pgMar w:top="480" w:bottom="480" w:left="480" w:right="480"/>',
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
