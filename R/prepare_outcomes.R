prev_visit <- function(k) ifelse(k == 3, 1, k - 1)
follow_up_visits <- function(max_follow_up) c(1, 3:max_follow_up)

add_cog_availability <- function(data, max_follow_up, minimum_tests = 1L) {
  cog_vars <- c("MMSE", "SDMT", "COWAT", "HVLT4")
  visits <- follow_up_visits(max_follow_up)

  for (k in visits) {
    cog_cols <- paste0("AV", k, "_", cog_vars)
    avail_var <- paste0("AV", k, "_CogAvailable")
    data[, (avail_var) := rowSums(!is.na(.SD)) >= minimum_tests, .SDcols = cog_cols]
  }

  future_var_next <- NULL
  for (k in rev(visits)) {
    avail_var <- paste0("AV", k, "_CogAvailable")
    future_var <- paste0("AV", k, "_CogAvailableOrLater")
    if (is.null(future_var_next)) {
      data[, (future_var) := get(avail_var)]
    } else {
      data[, (future_var) := get(avail_var) | get(future_var_next)]
    }
    future_var_next <- future_var
  }

  data
}

remove_cog_availability <- function(data, max_follow_up) {
  visits <- follow_up_visits(max_follow_up)
  flag_vars <- c(
    paste0("AV", visits, "_CogAvailable"),
    paste0("AV", visits, "_CogAvailableOrLater")
  )
  data[, (intersect(flag_vars, names(data))) := NULL]
  data
}

add_outcome_indicators <- function(
  data,
  max_follow_up = 11,
  minimum_tests_for_decline = 1,
  id_col = "shared_monash_id",
  censoring_availability_data = data
) {
  data <- add_cogdecline_outcome(data, max_follow_up, minimum_tests_for_decline, id_col)
  data <- add_cind_censoring(
    data,
    max_follow_up,
    minimum_tests_for_decline,
    id_col,
    censoring_availability_data
  )
  data <- add_censor_competing(data, "Dementia", max_follow_up)
  data <- add_death_censoring(data, max_follow_up)
  data
}

add_event_indicators <- function(
  data,
  outcome = "Cind",
  max_follow_up = 11
) {
  data <- annual_indicators_for_events(data, "Dementia", max_follow_up)
  data <- annual_indicators_for_events(data, "Cancer", max_follow_up)
  data <- annual_indicators_for_events(data, "CVD_protocol", max_follow_up)
  data <- annual_indicators_for_events(data, "Death", max_follow_up)
  data
}

# Create cognitive decline variable
add_cogdecline_outcome <- function(
  data,
  max_follow_up,
  minimum_tests_for_decline,
  id_col = "shared_monash_id"
) {
  visits <- follow_up_visits(max_follow_up)

  get_cog_decline <- function(cog_var) {
    # Baseline standard deviation of cog var
    var_sd <- sd(data[[paste0("BL_", cog_var)]], na.rm = TRUE)
    # Pivot data to long format
    cols <- intersect(paste0(c("BL", paste0("AV", visits)), "_", cog_var), names(data))

    long <- melt(
      data[, .SD, .SDcols = c(id_col, cols)],
      measure.vars = cols,
      id.vars = id_col,
      variable.name = "visit",
      value.name = "value"
    )

    # extract visit number for ordering
    long[, visit_num := gsub("_.*|AV", "", visit)]
    long[, visit_num := as.numeric(sub("BL", "0", visit_num))]
    setorderv(long, c(id_col, "visit_num"))

    # meets criteria?
    long[, BL := first(value), by = id_col]
    long[, decline := fifelse(value < (BL - (1.5 * var_sd)), 1, 0)]
    long[, `:=`(value = NULL, BL = NULL, visit = NULL)]
    setnames(long, "decline", paste0(cog_var, "_Decline"))

    long
  }

  # Merge Decline variable for each cognitive test

  long <- Reduce(
    function(x, y) {
      merge(x, y, by = c(id_col, "visit_num"), all = TRUE)
    },
    lapply(c("MMSE", "SDMT", "COWAT", "HVLT4"), get_cog_decline)
  )

  # Create overall Decline variable
  # If any test meets criteria for decline, Decline=1. If no tests meet criteria, Decline=0.
  # If not enough tests available to determine decline, Decline=NA.

  long[,
    Decline := fcase(
      rowSums(!is.na(.SD)) < minimum_tests_for_decline,
      NA_integer_,
      rowSums(.SD, na.rm = TRUE) > 0,
      1L,
      default = 0L
    ),
    .SDcols = patterns("_Decline")
  ]

  # If any future Decline is *not* present, Decline criteria are not met
  # I.e., cumsum(No decline) must equal sum(No decline)

  long[,
    cum_non_Decline := cumsum(fifelse(is.na(Decline), 0, 1 - Decline)),
    by = id_col
  ]
  long[,
    sum_non_Decline := sum(fifelse(is.na(Decline), 0, 1 - Decline)),
    by = id_col
  ]

  long[,
    Decline := fcase(
      is.na(Decline),
      NA_integer_,
      Decline == 1 & cum_non_Decline == sum_non_Decline,
      1L,
      default = 0L
    )
  ]

  # Back to wide format (exclude AV2 which has no scheduled visit)
  long <- long[visit_num != 2]
  wide <- dcast(long, paste0(id_col, " ~ visit_num"), value.var = "Decline")
  prefixes <- c("BL", paste0("AV", c(1, 3:max_follow_up)))
  setnames(wide, c(id_col, paste0(prefixes, "_Decline")))
  wide[, BL_Decline := NULL]

  # merge created Decline variables back into original data
  data <- merge(data, wide, by = id_col)

  data <- add_cog_availability(data, max_follow_up, minimum_tests_for_decline)

  # Cind is composite of cognitive decline and dementia.
  # If cognition is temporarily missing but later cognitive tests exist,
  # carry forward the previous annual Cind value.
  for (k in visits) {
    prefix <- paste0("AV", k, "_")
    decline_var <- paste0(prefix, "Decline")
    dem_var <- paste0(prefix, "Dementia")
    cind_var <- paste0(prefix, "Cind")

    if (k > 1) {
      prev_cind_var <- paste0("AV", prev_visit(k), "_Cind")
      cog_avail_var <- paste0(prefix, "CogAvailable")
      cog_future_var <- paste0(prefix, "CogAvailableOrLater")

      data[,
        (cind_var) := fcase(
          get(prev_cind_var) == 1,
          1L,
          get(dem_var) == 1,
          1L,
          !is.na(get(decline_var)),
          get(decline_var),
          !get(cog_avail_var) & get(cog_future_var) & !is.na(get(prev_cind_var)),
          get(prev_cind_var),
          default = NA_integer_
        )
      ]
    } else {
      data[,
        (cind_var) := fcase(
          get(dem_var) == 1,
          1L,
          !is.na(get(decline_var)),
          get(decline_var),
          default = NA_integer_
        )
      ]
    }
  }

  # After Decline first occurs, set all subsequent to 1
  for (k in visits[visits > 1]) {
    k_prev <- prev_visit(k)
    decline_var <- paste0("AV", k, "_Decline")
    prev_decline_var <- paste0("AV", k_prev, "_Decline")
    data[,
      (decline_var) := fcase(
        get(prev_decline_var) == 1,
        1L,
        default = get(decline_var)
      )
    ]
  }

  data <- remove_cog_availability(data, max_follow_up)
  data
}

# Convert days to event to annual event indicator
annual_indicators_for_events <- function(data, event, max_follow_up) {
  for (k in 1:max_follow_up) {
    # definitions
    var <- paste0("AV", k, "_", event)
    limit <- 365 * k
    event_dsr <- paste0(event, "_DSR")
    visit_dsr <- paste0("AV", k, "_DSR")
    next_visit_dsr <- paste0("AV", k + 1, "_DSR")
    event_before_next_visit <- if (k == max_follow_up || !next_visit_dsr %in% names(data)) {
      TRUE
    } else {
      is.na(data[[next_visit_dsr]]) | data[[event_dsr]] < data[[next_visit_dsr]]
    }

    # create indicator
    data[,
      (var) := fcase(
        get(event) == 1 & get(event_dsr) < limit & event_before_next_visit,
        1,
        get(event) != 1 & get(event_dsr) < limit,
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

add_cind_censoring <- function(
  data,
  max_follow_up,
  minimum_tests_for_decline = 1L,
  id_col = "shared_monash_id",
  censoring_availability_data = data
) {
  visits <- follow_up_visits(max_follow_up)
  flag_vars <- c(
    paste0("AV", visits, "_CogAvailable"),
    paste0("AV", visits, "_CogAvailableOrLater")
  )

  availability_data <- add_cog_availability(
    copy(censoring_availability_data),
    max_follow_up,
    minimum_tests_for_decline
  )
  availability_data <- availability_data[, .SD, .SDcols = c(id_col, flag_vars)]

  data[, (intersect(flag_vars, names(data))) := NULL]
  data <- merge(data, availability_data, by = id_col, all.x = TRUE, sort = FALSE)

  for (k in visits) {
    prefix <- paste0("AV", k, "_")
    var_cens <- paste0(prefix, "Cind_Cens")
    var_compete <- paste0(prefix, "Cind_Compete")
    var_death <- paste0(prefix, "Death")
    var_event <- paste0(prefix, "Cind")
    var_cog_future <- paste0(prefix, "CogAvailableOrLater")

    # Death before Cind is a competing event.
    data[,
      (var_compete) := fcase(
        (get(var_event) == 0 | is.na(get(var_event))) & get(var_death) == 1,
        1,
        default = 0
      )
    ]

    # Censor only once cognition is absent from this visit onward.
    data[,
      (var_cens) := fcase(
        (is.na(get(var_event)) | get(var_event) != 1) &
          (is.na(get(var_death)) | get(var_death) == 0) &
          !get(var_cog_future),
        1,
        default = 0
      )
    ]
  }

  # Censoring and competing event are absorbing.
  # Set censoring and competing to missing after Cind occurs.
  for (k in visits[visits > 1]) {
    k_prev <- prev_visit(k)
    var_cens <- paste0("AV", k, "_Cind_Cens")
    var_cens_prev <- paste0("AV", k_prev, "_Cind_Cens")
    var_compete <- paste0("AV", k, "_Cind_Compete")
    var_compete_prev <- paste0("AV", k_prev, "_Cind_Compete")
    var_event_prev <- paste0("AV", k_prev, "_Cind")

    data[,
      (var_cens) := fcase(
        get(var_cens_prev) == 1,
        1,
        get(var_event_prev) == 1 | get(var_compete_prev) == 1,
        NA,
        default = get(var_cens)
      )
    ]

    data[,
      (var_compete) := fcase(
        get(var_compete_prev) == 1,
        1,
        get(var_event_prev) == 1 | get(var_cens) == 1,
        NA,
        default = get(var_compete)
      )
    ]
  }

  for (k in visits) {
    var_event <- paste0("AV", k, "_Cind")
    var_cens <- paste0("AV", k, "_Cind_Cens")
    data[get(var_cens) == 1, (var_event) := NA_integer_]
  }

  data <- remove_cog_availability(data, max_follow_up)
  data
}

# add censoring and competing event indicators to data
add_censor_competing <- function(data, outcome, max_follow_up) {
  for (k in follow_up_visits(max_follow_up)) {
    var_cens <- paste0("AV", k, "_", outcome, "_Cens")
    var_compete <- paste0("AV", k, "_", outcome, "_Compete")
    var_death <- paste0("AV", k, "_", "Death")
    var_event <- paste0("AV", k, "_", outcome)

    # Competing event indicators
    data[,
      (var_compete) := fcase(
        (get(var_event) == 0 | is.na(get(var_event))) & get(var_death) == 1,
        1,
        default = 0
      )
    ]

    # censoring indicators
    data[,
      (var_cens) := fcase(
        is.na(get(var_event)) &
          (is.na(get(var_death)) | get(var_death) == 0),
        1,
        default = 0
      )
    ]
  }

  # Censoring and competing event are absorbing.
  # Set censoring and competing to missing after event occurs.
  for (k in follow_up_visits(max_follow_up)[-1]) {
    k_prev <- prev_visit(k)
    var_cens <- paste0("AV", k, "_", outcome, "_Cens")
    var_cens_prev <- paste0("AV", k_prev, "_", outcome, "_Cens")
    var_compete <- paste0("AV", k, "_", outcome, "_Compete")
    var_compete_prev <- paste0("AV", k_prev, "_", outcome, "_Compete")
    var_event_prev <- paste0("AV", k_prev, "_", outcome)

    data[,
      (var_cens) := fcase(
        get(var_cens_prev) == 1,
        1,
        get(var_event_prev) == 1 | get(var_compete_prev) == 1,
        NA,
        default = get(var_cens)
      )
    ]

    data[,
      (var_compete) := fcase(
        get(var_compete_prev) == 1,
        1,
        get(var_event_prev) == 1 | get(var_cens) == 1,
        NA,
        default = get(var_compete)
      )
    ]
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

# Add censoring for death outcome (no competing events - death is terminal)
add_death_censoring <- function(data, max_follow_up) {
  for (k in follow_up_visits(max_follow_up)) {
    var_cens <- paste0("AV", k, "_Death_Cens")
    var_compete <- paste0("AV", k, "_Death_Compete")
    var_death <- paste0("AV", k, "_Death")

    # No competing events for death - always 0
    data[, (var_compete) := 0]

    # Censoring: lost to follow-up (no death observed and no death occurred)
    data[,
      (var_cens) := fcase(
        is.na(get(var_death)),
        1,
        default = 0
      )
    ]
  }

  # Censoring is absorbing, set to missing after death occurs
  for (k in follow_up_visits(max_follow_up)[-1]) {
    k_prev <- prev_visit(k)
    var_cens <- paste0("AV", k, "_Death_Cens")
    var_cens_prev <- paste0("AV", k_prev, "_Death_Cens")
    var_death_prev <- paste0("AV", k_prev, "_Death")

    data[,
      (var_cens) := fcase(
        get(var_cens_prev) == 1,
        1,
        get(var_death_prev) == 1,
        NA,
        default = get(var_cens)
      )
    ]
  }

  data
}
