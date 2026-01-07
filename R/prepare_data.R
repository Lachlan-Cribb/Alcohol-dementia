add_cogimp_outcome <- function(data, max_follow_up = 11) {
  get_cind <- function(cog_var, max_follow_up) {
    # Baseline standard deviation of cog var
    var_sd <- sd(data[[paste0("BL_", cog_var)]], na.rm = T)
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
    long[,
      visit_num := ifelse(
        grepl("BL_", visit),
        0,
        as.numeric(gsub("\\D", "", visit))
      )
    ]
    setorder(long, shared_monash_id, visit_num)

    # meets criteria?
    long[, BL := first(value), by = "shared_monash_id"]
    long[, cind := ifelse(value < (BL - (1.5 * var_sd)), 1, 0)]
    long[, visit := sub(cog_var, "", visit)]
    long[, `:=`(value = NULL, BL = NULL, visit_num = NULL)]
    setnames(long, "cind", paste0(cog_var, "_Cind"))

    long

    # # back to wide format
    # wide <- dcast(long, shared_monash_id ~ visit, value.var = "cind")
    # # rename columns
    # prefix <- c("BL_", paste0("AV", 1:max_follow_up, "_"))
    # setnames(wide, names(wide)[-1], paste0(prefix, cog_var, "_Cind"))

    # wide
  }

  long <- Reduce(
    function(x, y) merge(x, y, by = c("shared_monash_id", "visit"), all = TRUE),
    lapply(c("MMSE", "SDMT", "COWAT", "HVLT4"), get_cind, max_follow_up)
  )

  long[,
    Cind := ifelse(
      rowSums(.SD, na.rm = TRUE) * NA^(rowSums(!is.na(.SD)) == 0) > 0,
      1,
      0
    ),
    .SDcols = patterns("_Cind")
  ]

  # If any future CIND is not present, CIND criteria are not met
}

# Add event indicators to data
add_event_indicators <- function(
  data,
  outcome = "Dementia",
  max_follow_up = 11
) {
  data <- annual_indicators_for_events(data, "Dementia", max_follow_up)
  data <- annual_indicators_for_events(data, "Cancer", max_follow_up)
  data <- annual_indicators_for_events(data, "CVD_protocol", max_follow_up)
  data <- annual_indicators_for_events(data, "Death", max_follow_up)
  data <- add_censor_competing(data, outcome, max_follow_up)
  data
}

# Convert days to event to annual event indicator
annual_indicators_for_events <- function(data, event, max_follow_up) {
  for (i in 1:max_follow_up) {
    # definitions
    var <- paste0("AV", i, "_", event)
    limit <- 365 * i
    event_dsr <- paste0(event, "_DSR")
    visit_dsr <- paste0("AV", i, "_DSR")
    next_visit_dsr <- paste0("AV", i + 1, "_DSR")
    event_before_next_visit <- is.na(data[[next_visit_dsr]]) |
      data[[event_dsr]] < data[[next_visit_dsr]]

    # create indicator
    data[[var]] <- fcase(
      data[[event]] == 1 & data[[event_dsr]] < limit & event_before_next_visit,
      1,
      !data[[event]] == 1 & data[[event_dsr]] < limit,
      NA,
      default = 0
    )
  }

  #  events are abosrbing - once true, always true
  for (i in 2:max_follow_up) {
    var <- paste0("AV", i, "_", event)
    var_prev <- paste0("AV", i - 1, "_", event)
    data[[var]] <- ifelse(data[[var_prev]] == 1, 1, data[[var]])
  }

  data
}

# add censoring and competing event indicators to data
add_censor_competing <- function(data, outcome, max_follow_up) {
  for (i in 1:max_follow_up) {
    var_cens <- paste0("AV", i, "_C")
    var_compete <- paste0("AV", i, "_", "Compete")
    var_death <- paste0("AV", i, "_", "Death")
    var_event <- paste0("AV", i, "_", outcome)

    # Competing event indicators
    data[[var_compete]] <- fcase(
      (data[[var_event]] == 0 | is.na(data[[var_event]])) &
        data[[var_death]] == 1,
      1,
      default = 0
    )

    # censoring indicators
    data[[var_cens]] <- fcase(
      is.na(data[[var_event]]) &
        (is.na(data[[var_death]]) | data[[var_death]] == 0),
      1,
      default = 0
    )
  }

  # Censoring and competing event are absorbing.
  # Set censoring and competing to missing after event occurs.
  for (i in 2:max_follow_up) {
    var_cens <- paste0("AV", i, "_C")
    var_cens_prev <- paste0("AV", i - 1, "_C")
    var_compete <- paste0("AV", i, "_", "Compete")
    var_compete_prev <- paste0("AV", i - 1, "_", "Compete")
    var_event_prev <- paste0("AV", i - 1, "_", outcome)

    data[[var_cens]] <- fcase(
      data[[var_cens_prev]] == 1,
      1,
      data[[var_event_prev]] == 1 | data[[var_compete_prev]] == 1,
      NA,
      default = data[[var_cens]]
    )

    data[[var_compete]] <- fcase(
      data[[var_compete_prev]] == 1,
      1,
      data[[var_event_prev]] == 1 | data[[var_cens_prev]] == 1,
      NA,
      default = data[[var_compete]]
    )
  }

  data
}

# Compute total weekly alcohol intake
total_weekly_alcohol <- function(
  data,
  threshold = 21,
  final_exposure_time = 6
) {
  for (i in c("BL", paste0("AV", 1:final_exposure_time))) {
    new_quantity_var <- paste0(i, "_Alc_Quantity")
    old_quantity_var <- paste0(i, "_AlcNo")
    new_freq_var <- paste0(i, "_Alc_Freq")
    old_freq_var <- paste0(i, "_AlcDays")
    total_var <- paste0(i, "_Alc_Total")
    alc_binary <- paste0(i, "_Alc_Binary")

    # Quantity per standard drinking day
    data[[new_quantity_var]] <- fcase(
      data[[old_quantity_var]] == 1,
      1.5,
      data[[old_quantity_var]] == 2,
      3.5,
      data[[old_quantity_var]] == 3,
      6.5,
      data[[old_quantity_var]] == 4,
      10.5,
      data[[old_quantity_var]] == 5,
      16.5,
      data[[old_quantity_var]] == 6,
      24
    )

    # Frequency of drinking per week
    data[[new_freq_var]] <- fcase(
      data[[old_freq_var]] == 1,
      0.5,
      data[[old_freq_var]] == 2,
      1.5,
      data[[old_freq_var]] == 3,
      3.5,
      data[[old_freq_var]] == 4,
      5.5,
      data[[old_freq_var]] == 5,
      7
    )

    data[[total_var]] <- data[[new_quantity_var]] * data[[new_freq_var]]
    data[[alc_binary]] <- ifelse(data[[total_var]] <= threshold, 1, 0)
  }

  data
}
