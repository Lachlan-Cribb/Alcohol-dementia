prev_visit <- function(k) ifelse(k == 3, 1, k - 1)
follow_up_visits <- function(max_follow_up) c(1, 3:max_follow_up)

# Add anual event indicators for dementia and covariates
add_event_indicators <- function(data, max_follow_up) {
  data <- annual_indicators_for_events(data, "Dementia", max_follow_up)
  data <- annual_indicators_for_events(data, "Cancer", max_follow_up)
  data <- annual_indicators_for_events(data, "CVD_protocol", max_follow_up)
  data <- annual_indicators_for_events(data, "Death", max_follow_up)
  data
}

# Convert days to event to annual event indicator
annual_indicators_for_events <- function(data, event, max_follow_up) {
  # Events are assigned by fixed annual cutoffs because the next visit may not occur.
  # When the next visit date is observed, require the event to precede that visit so
  # AV{k}_event does not include events after AV{k+1} covariate measurement.
  for (k in 1:max_follow_up) {
    # definitions
    var <- paste0("AV", k, "_", event)
    limit <- 365 * k
    event_dsr <- paste0(event, "_DSR")
    next_visit_dsr <- paste0("AV", k + 1, "_DSR")
    event_before_next_visit <- if (!next_visit_dsr %in% names(data)) {
      TRUE
    } else {
      is.na(data[[next_visit_dsr]]) | data[[event_dsr]] < data[[next_visit_dsr]]
    }

    # create indicator
    data[,
      (var) := fcase(
        get(event) == 1 & get(event_dsr) <= limit & event_before_next_visit,
        1,
        get(event) != 1 & get(event_dsr) <= limit,
        NA,
        default = 0
      )
    ]
  }

  #  events are absorbing - once true, always true
  for (k in 2:max_follow_up) {
    var <- paste0("AV", k, "_", event)
    var_prev <- paste0("AV", k - 1, "_", event)
    data[,
      (var) := fcase(
        get(var_prev) == 1,
        1,
        default = get(var)
      )
    ]
  }

  data
}

add_outcome_indicators <- function(
  data,
  max_follow_up,
  id_col = "shared_monash_id"
) {
  data <- add_cogdecline_outcome(data, max_follow_up, id_col)
  data <- add_cind(data, max_follow_up)
  data <- add_competing_event(data, "Death", max_follow_up)
  data <- add_competing_event(data, "Dementia", max_follow_up)
  data <- add_competing_event(data, "Decline", max_follow_up)
  data <- add_competing_event(data, "Cind", max_follow_up)

  data
}

# Add the CIND composite outcome and competing event indicators
add_cind <- function(data, max_follow_up) {
  visits <- follow_up_visits(max_follow_up)

  # CIND is a composite of decline and dementia and is absorbing
  for (k in visits) {
    prefix <- paste0("AV", k, "_")
    var_event <- paste0(prefix, "Cind")
    var_decline <- paste0(prefix, "Decline")
    var_dementia <- paste0(prefix, "Dementia")

    data[,
      (var_event) := fcase(
        get(var_decline) == 1 | get(var_dementia) == 1,
        1L,
        is.na(get(var_decline)) | is.na(get(var_dementia)),
        NA_integer_,
        default = 0L
      )
    ]

    if (k > 1) {
      var_event_prev <- paste0("AV", prev_visit(k), "_Cind")
      data[, (var_event) := fcase(get(var_event_prev) == 1, 1L, default = get(var_event))]
    }
  }
  data
}

# add competing event indicators to data and ensure events follow logical sequence
add_competing_event <- function(data, outcome, max_follow_up) {
  # Create competing event indicator and set censoring to zero after event occurs
  visits <- follow_up_visits(max_follow_up)

  for (k in visits) {
    prefix <- paste0("AV", k, "_")
    var_cens <- paste0(prefix, outcome, "_Cens")
    var_compete <- paste0(prefix, outcome, "_Compete")
    var_death <- paste0(prefix, "Death")
    var_event <- paste0(prefix, outcome)

    if (outcome == "Death") {
      # No competing events for death - always 0
      data[, (var_compete) := 0L]
      data
    } else {
      # Death before event is a competing event.
      data[,
        (var_compete) := fcase(
          (get(var_event) == 0 | is.na(get(var_event))) & get(var_death) == 1,
          1L,
          default = 0L
        )
      ]

      # set censoring to 0 if event or competing event occurred in previous visit
      if (k > 1) {
        prefix <- paste0("AV", prev_visit(k), "_")
        prev_event <- paste0(prefix, outcome)
        prev_compete <- paste0(prefix, outcome, "_Compete")
        data[,
          (var_cens) := fcase(
            get(prev_event) == 1L,
            0L,
            get(prev_compete) == 1L,
            0L,
            default = get(var_cens)
          )
        ]
      }
    }
  }

  # Set competing to missing after event or censoring occurs.
  for (k in visits[visits > 1]) {
    k_prev <- prev_visit(k)
    var_cens <- paste0("AV", k, "_", outcome, "_Cens")
    var_compete <- paste0("AV", k, "_", outcome, "_Compete")
    var_compete_prev <- paste0("AV", k_prev, "_", outcome, "_Compete")
    var_event_prev <- paste0("AV", k_prev, "_", outcome)

    data[,
      (var_compete) := fcase(
        get(var_compete_prev) == 1,
        1L,
        get(var_event_prev) == 1 | get(var_cens) == 1,
        NA_integer_,
        default = get(var_compete)
      )
    ]
  }

  # ensure events are set to NA after censoring occurs
  for (k in visits) {
    var_event <- paste0("AV", k, "_", outcome)
    var_cens <- paste0("AV", k, "_", outcome, "_Cens")
    data[get(var_cens) == 1, (var_event) := NA_integer_]
  }

  data
}

make_completion_indicator <- function(
  data,
  eligible_data,
  max_follow_up,
  id_col = "shared_monash_id",
  completion_source = "Live_Alone"
) {
  visits <- follow_up_visits(max_follow_up)
  eligible_ids <- eligible_data[, .SD, .SDcols = id_col]
  completion_data <- merge(
    eligible_ids,
    data,
    by = id_col,
    all.x = TRUE
  )

  for (k in visits) {
    prefix <- paste0("AV", k, "_")
    completed_var <- paste0(prefix, "Completed")
    source_var <- paste0(prefix, completion_source)

    completion_data[,
      (completed_var) := fifelse(
        !is.na(get(source_var)),
        1L,
        0L
      )
    ]
  }

  completed_or_later_var_next <- NULL
  for (k in rev(visits)) {
    completed_var <- paste0("AV", k, "_Completed")
    completed_later_var <- paste0("AV", k, "_CompletedLater")
    completed_or_later_var <- paste0("AV", k, "_CompletedOrLater")

    if (is.null(completed_or_later_var_next)) {
      completion_data[, (completed_later_var) := FALSE]
    } else {
      completion_data[, (completed_later_var) := get(completed_or_later_var_next)]
    }

    completion_data[,
      (completed_or_later_var) := get(completed_later_var) | get(completed_var) == 1L
    ]
    completed_or_later_var_next <- completed_or_later_var
  }

  for (k in visits) {
    prefix <- paste0("AV", k, "_")
    completed_var <- paste0(prefix, "Completed")
    completed_later_var <- paste0(prefix, "CompletedLater")
    not_completed_var <- paste0(prefix, "NotCompleted")
    cens_var <- paste0(prefix, "NotCompleted_Cens")
    compete_var <- paste0(prefix, "NotCompleted_Compete")
    death_var <- paste0(prefix, "Death")

    completion_data[,
      (not_completed_var) := fcase(
        get(completed_var) == 0L &
          !get(completed_later_var) &
          (is.na(get(death_var)) | get(death_var) == 0L),
        1L,
        default = 0L
      )
    ]

    completion_data[, (cens_var) := 0L]

    completion_data[,
      (compete_var) := fcase(
        get(not_completed_var) == 0L & get(death_var) == 1L,
        1L,
        default = 0L
      )
    ]
  }

  for (k in visits[visits > 1L]) {
    k_prev <- prev_visit(k)
    not_completed_var <- paste0("AV", k, "_NotCompleted")
    not_completed_prev_var <- paste0("AV", k_prev, "_NotCompleted")
    compete_var <- paste0("AV", k, "_NotCompleted_Compete")
    compete_prev_var <- paste0("AV", k_prev, "_NotCompleted_Compete")

    completion_data[,
      (not_completed_var) := fcase(
        get(not_completed_prev_var) == 1L,
        1L,
        get(compete_prev_var) == 1L,
        NA_integer_,
        default = get(not_completed_var)
      )
    ]

    completion_data[,
      (compete_var) := fcase(
        get(compete_prev_var) == 1L,
        1L,
        get(not_completed_prev_var) == 1L,
        NA_integer_,
        default = get(compete_var)
      )
    ]
  }

  outcome_cols <- grep(
    "^AV[0-9]+_(Completed|NotCompleted|NotCompleted_Cens|NotCompleted_Compete)$",
    names(completion_data),
    value = TRUE
  )

  completion_data[, .SD, .SDcols = c(id_col, outcome_cols)]
}
