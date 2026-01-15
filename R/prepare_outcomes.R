add_outcome_indicators <- function(data, outcome = "Cind", max_follow_up = 11) {
  data <- add_cogdecline_outcome(data, max_follow_up)
  data <- add_censor_competing(data, "Cind", max_follow_up)
  data <- add_censor_competing(data, "Dementia", max_follow_up)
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
add_cogdecline_outcome <- function(data, max_follow_up) {
  get_cog_decline <- function(cog_var) {
    # Baseline standard deviation of cog var
    var_sd <- sd(data[[paste0("BL_", cog_var)]], na.rm = TRUE)
    # Pivot data to long format
    cols <- grep(cog_var, names(data), value = TRUE)

    long <- melt(
      data[, .SD, .SDcols = c("shared_monash_id", cols)],
      measure.vars = cols,
      id.vars = "shared_monash_id",
      variable.name = "visit",
      value.name = "value"
    )

    # extract visit number for ordering
    long[, visit_num := gsub("_.*|AV", "", visit)]
    long[, visit_num := as.numeric(sub("BL", "0", visit_num))]
    setorder(long, shared_monash_id, visit_num)

    # meets criteria?
    long[, BL := first(value), by = "shared_monash_id"]
    long[, decline := fifelse(value < (BL - (1.5 * var_sd)), 1, 0)]
    long[, `:=`(value = NULL, BL = NULL, visit = NULL)]
    setnames(long, "decline", paste0(cog_var, "_Decline"))

    long
  }

  # Merge Decline variable for each cognitive test

  long <- Reduce(
    function(x, y) {
      merge(x, y, by = c("shared_monash_id", "visit_num"), all = TRUE)
    },
    lapply(c("MMSE", "SDMT", "COWAT", "HVLT4"), get_cog_decline)
  )

  # Create overall Decline variable

  long[,
    Decline := fcase(
      rowSums(.SD) == 0 & rowSums(is.na(.SD)) == 0,
      0L,
      rowSums(.SD, na.rm = TRUE) > 0,
      1L,
      default = NA_integer_
    ),
    .SDcols = patterns("_Decline")
  ]

  # If any future Decline is not present, Decline criteria are not met

  long[,
    cum_non_Decline := cumsum(fifelse(is.na(Decline), 0, 1 - Decline)),
    by = "shared_monash_id"
  ]
  long[,
    sum_non_Decline := sum(fifelse(is.na(Decline), 0, 1 - Decline)),
    by = "shared_monash_id"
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

  # Back to wide format
  wide <- dcast(long, shared_monash_id ~ visit_num, value.var = "Decline")
  prefices <- c("BL", paste0("AV", c(1, 3:max_follow_up)))
  setnames(wide, c("shared_monash_id", paste0(prefices, "_Decline")))
  wide[, BL_Decline := NULL]

  # merge created Decline variables back into original data
  data <- merge(data, wide, by = "shared_monash_id")

  # Cind is composite of cognitive decline and dementia
  for (k in c(1, 3:max_follow_up)) {
    k_prev <- ifelse(k == 3, 1, k - 1)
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

  # After Cind or Decline first occurs, set all subsequent to 1
  for (k in 3:max_follow_up) {
    k_prev <- ifelse(k == 3, 1, k - 1)
    cind_var <- paste0("AV", k, "_Cind")
    prev_cind_var <- paste0("AV", k_prev, "_Cind")
    decline_var <- paste0("AV", k, "_Decline")
    prev_decline_var <- paste0("AV", k_prev, "_Decline")
    data[,
      (cind_var) := fcase(
        get(prev_cind_var) == 1,
        1L,
        default = get(cind_var)
      )
    ]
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
        !get(event) == 1 & get(event_dsr) < limit,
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
    k_prev <- ifelse(k == 3, 1, k - 1)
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
