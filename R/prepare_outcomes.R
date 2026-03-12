prev_visit <- function(k) ifelse(k == 3, 1, k - 1)

add_outcome_indicators <- function(data, max_follow_up = 11, id_col = "shared_monash_id") {
  data <- add_cogdecline_outcome(data, max_follow_up, id_col)
  data <- add_censor_competing(data, "Cind", max_follow_up)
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
add_cogdecline_outcome <- function(data, max_follow_up, id_col = "shared_monash_id") {
  get_cog_decline <- function(cog_var) {
    # Baseline standard deviation of cog var
    var_sd <- sd(data[[paste0("BL_", cog_var)]], na.rm = TRUE)
    # Pivot data to long format
    cols <- grep(cog_var, names(data), value = TRUE)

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

  long[,
    Decline := fcase(
      rowSums(!is.na(.SD)) == 0,
      NA_integer_,
      rowSums(.SD, na.rm = TRUE) > 0,
      1L,
      default = 0L
    ),
    .SDcols = patterns("_Decline")
  ]

  # If any future Decline is not present, Decline criteria are not met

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

  # Cind is composite of cognitive decline and dementia
  for (k in c(1, 3:max_follow_up)) {
    k_prev <- prev_visit(k)
    prefix <- paste0("AV", k, "_")
    prefix_prev <- paste0("AV", k_prev, "_")
    decline_var <- paste0(prefix, "Decline")
    decline_var_prev <- paste0(prefix_prev, "Decline")
    dem_var <- paste0(prefix, "Dementia")
    cind_var <- paste0(prefix, "Cind")
    # must have been at risk for decline (uncensored)
    if (k > 1) {
      data[,
        (cind_var) := fcase(
          !is.na(get(decline_var_prev)) &
            (get(decline_var) == 1 | get(dem_var) == 1),
          1L,
          default = get(decline_var)
        )
      ]
    } else {
      data[,
        (cind_var) := fcase(
          get(decline_var) == 1 | get(dem_var) == 1,
          1L,
          default = get(decline_var)
        )
      ]
    }
  }

  # After Cind first occurs, set all subsequent to 1
  for (k in 3:max_follow_up) {
    k_prev <- prev_visit(k)
    cind_var <- paste0("AV", k, "_Cind")
    prev_cind_var <- paste0("AV", k_prev, "_Cind")
    data[,
      (cind_var) := fcase(
        get(prev_cind_var) == 1,
        1L,
        default = get(cind_var)
      )
    ]
  }

  # After Decline first occurs, set all subsequent to 1
  for (k in 3:max_follow_up) {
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
    event_before_next_visit <- is.na(data[[next_visit_dsr]]) |
      data[[event_dsr]] < data[[next_visit_dsr]]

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

# add censoring and competing event indicators to data
add_censor_competing <- function(data, outcome, max_follow_up) {
  for (k in c(1, 3:max_follow_up)) {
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
  for (k in 3:max_follow_up) {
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

# Add censoring for death outcome (no competing events - death is terminal)
add_death_censoring <- function(data, max_follow_up) {
  for (k in c(1, 3:max_follow_up)) {
    var_cens <- paste0("AV", k, "_Death_Cens")
    var_compete <- paste0("AV", k, "_Death_Compete")
    var_death <- paste0("AV", k, "_Death")

    # No competing events for death - always 0
    data[, (var_compete) := 0]

    # Censoring: lost to follow-up (no death observed and no death occurred)
    data[, (var_cens) := fcase(
      is.na(get(var_death)),
      1,
      default = 0
    )]
  }

  # Censoring is absorbing, set to missing after death occurs
  for (k in 3:max_follow_up) {
    k_prev <- prev_visit(k)
    var_cens <- paste0("AV", k, "_Death_Cens")
    var_cens_prev <- paste0("AV", k_prev, "_Death_Cens")
    var_death_prev <- paste0("AV", k_prev, "_Death")

    data[, (var_cens) := fcase(
      get(var_cens_prev) == 1,
      1,
      get(var_death_prev) == 1,
      NA,
      default = get(var_cens)
    )]
  }

  data
}

prepare_for_est <- function(
  data,
  exposure,
  cens,
  compete,
  outcome,
  baseline_covs,
  time_varying_covs,
  id_col = "shared_monash_id"
) {
  # rename id variable to id
  setnames(data, id_col, "id", skip_absent = TRUE)

  # set exposure to "A"
  exposure_vars <- grep(exposure, names(data), value = TRUE, fixed = TRUE)
  setnames(data, exposure_vars, sub(exposure, "A", exposure_vars, fixed = TRUE))

  # set outcome names to Y
  outcome_vars <- grep(paste0(outcome, "$"), names(data), value = TRUE)
  setnames(data, outcome_vars, sub(outcome, "Y", outcome_vars, fixed = TRUE))

  # set compete names to D
  compete_vars <- grep(compete, names(data), value = TRUE, fixed = TRUE)
  setnames(data, compete_vars, sub(compete, "D", compete_vars, fixed = TRUE))

  # set censoring names to C
  cens_vars <- grep(cens, names(data), value = TRUE, fixed = TRUE)
  setnames(data, cens_vars, sub(cens, "C", cens_vars, fixed = TRUE))

  # rename AV*_X to X_*
  setnames(data, names(data), sub("^AV([0-9]+)_(.+)$", "\\2_\\1", names(data)))

  # drop unneeded variables
  cens_vars <- grep("^C_[0-9]", names(data), value = TRUE)
  to_keep <- paste(
    "^id$|^A_|^D_|^Y_",
    paste0("^", cens_vars, "$", collapse = "|"),
    paste0("^", baseline_covs, "$", collapse = "|"),
    paste0("^", time_varying_covs, "_[0-9]+$", collapse = "|"),
    sep = "|"
  )
  data <- data[, .SD, .SDcols = patterns(to_keep)]

  # order columns by time
  suffix_str <- sub(".*_([0-9]+)$", "\\1", names(data))
  suffix_str[!grepl("_[0-9]+$", names(data))] <- "0"
  suffix <- as.integer(suffix_str)
  setcolorder(data, order(suffix))

  # Set Y=0 where D=1 (can't have outcome if competing event occurred)
  # This handles cases where death occurs before cognitive testing
  for (k in 1:11) {
    d_var <- paste0("D_", k)
    y_var <- paste0("Y_", k)
    if (d_var %in% names(data) && y_var %in% names(data)) {
      data[get(d_var) == 1 & is.na(get(y_var)), (y_var) := 0]
    }
  }

  data
}
