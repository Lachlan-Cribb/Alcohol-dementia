cap_follow_up <- function(
  data,
  end_of_follow_up,
  outcome_follow_up = end_of_follow_up + 1L
) {
  outcome_vars <- c(
    "Cind",
    "Cind_Cens",
    "Cind_Compete",
    "Dementia",
    "Dementia_Cens",
    "Dementia_Compete",
    "Death",
    "Death_Cens",
    "Death_Compete"
  )

  av_cols <- grepl("^AV[0-9]+_", names(data))
  av_time <- rep(NA_integer_, length(names(data)))
  av_time[av_cols] <- as.integer(sub("^AV([0-9]+)_.*$", "\\1", names(data)[av_cols]))
  av_var <- sub("^AV[0-9]+_", "", names(data))

  keep <- !av_cols |
    av_time <= end_of_follow_up |
    (av_time == outcome_follow_up & av_var %in% outcome_vars)

  data[, .SD, .SDcols = names(data)[keep]]
}
