# Create cognitive decline variable
add_cogdecline_outcome <- function(
  data,
  max_follow_up,
  minimum_tests_for_decline = 2L,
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
  cog_vars <- c("MMSE", "SDMT", "COWAT", "HVLT4")

  long <- Reduce(
    function(x, y) {
      merge(x, y, by = c(id_col, "visit_num"), all = TRUE)
    },
    lapply(cog_vars, get_cog_decline)
  )

  # Merge in censoring variable
  cens_vars <- grep("Decline_Cens$", names(data), value = TRUE)
  cens_long <- melt(
    data[, .SD, .SDcols = c(id_col, cens_vars)],
    measure.vars = cens_vars,
    id.vars = id_col,
    variable.name = "visit",
    value.name = "Decline_Cens"
  )
  # extract visit number for ordering
  cens_long[, visit_num := gsub("_.*|AV", "", visit)]
  cens_long[, visit_num := as.numeric(sub("BL", "0", visit_num))]
  cens_long[, visit := NULL]

  long <- merge(long, cens_long, by = c(id_col, "visit_num"), all = TRUE)

  # Create overall Decline variable
  # If enough tests meet criteria for decline, Decline=1.
  # If too few tests meet criteria, Decline=0.
  # If not enough tests available to determine decline, Decline=NA.

  long[,
    Decline := fcase(
      rowSums(.SD, na.rm = TRUE) >= minimum_tests_for_decline & Decline_Cens == 0,
      1L,
      Decline_Cens == 1 | is.na(Decline_Cens),
      NA_integer_,
      default = 0L
    ),
    .SDcols = patterns("_Decline$")
  ]

  # Back to wide format (exclude AV2 which has no scheduled visit)
  long <- long[visit_num != 2]
  wide <- dcast(long, paste0(id_col, " ~ visit_num"), value.var = "Decline")
  prefixes <- c("BL", paste0("AV", c(1, 3:max_follow_up)))
  setnames(wide, c(id_col, paste0(prefixes, "_Decline")))
  wide[, BL_Decline := NULL]

  # merge created Decline variables back into original data
  data <- merge(data, wide, by = id_col)

  # Imputed scores after death cannot identify a new decline event. Apply this
  # before carrying earlier decline forward, and preserve prior censoring.
  for (k in visits) {
    decline_var <- paste0("AV", k, "_Decline")
    cens_var <- paste0("AV", k, "_Decline_Cens")
    after_death_var <- paste0("AV", k, "_CogAfterDeath")
    data[get(after_death_var) & get(cens_var) == 0L, (decline_var) := 0L]
  }

  # Outcome is first meeting criteria for cognitive decline, then absorbing.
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

  data
}
