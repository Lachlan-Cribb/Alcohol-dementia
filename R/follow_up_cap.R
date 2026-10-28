cap_follow_up <- function(data, end_of_follow_up) {
  # exclude all variables after end of follow-up, except for cognition and dementia variables
  # which are excluded at end of follow-up + 1
  final <- end_of_follow_up
  keep_vars <- grep(paste0(paste0("AV", 1:final, "_"), collapse = "|"), names(data), value = TRUE)
  event_prefix <- paste0("AV", final + 1, "_")
  event_vars <- c(
    "Death",
    "Death_Cens",
    "Dementia",
    "Dementia_Cens",
    "Decline_Cens",
    "Cind_Cens",
    "CogObserved",
    "CogAfterDeath",
    "SDMT",
    "MMSE",
    "COWAT",
    "HVLT4"
  )
  event_vars <- paste0(event_prefix, event_vars)
  keep_vars <- unique(c(keep_vars, event_vars))
  bl_vars <- names(data)[!startsWith(names(data), "AV")]
  all_vars <- unique(c(bl_vars, keep_vars))
  data[, ..all_vars]
}

cap_follow_up_noc <- function(data, end_of_follow_up) {
  # exclude all variables after end of follow-up, except for cognition and dementia variables
  # which are excluded at end of follow-up + 1
  final <- end_of_follow_up
  keep_vars <- grep(paste0(paste0("AV", 1:final, "_"), collapse = "|"), names(data), value = TRUE)
  event_prefix <- paste0("AV", final + 1, "_")
  event_vars <- c(
    "Death",
    "Death_Cens",
    "Dementia",
    "Dementia_Cens",
    "Decline_Cens",
    "Cind_Cens",
    "CogObserved",
    "CogAfterDeath",
    "SDMT",
    "MMSE",
    "COWAT",
    "HVLT4",
    "Withdrawn",
    "Withdrawn_Cens",
    "Withdrawn_Compete"
  )
  event_vars <- paste0(event_prefix, event_vars)
  keep_vars <- unique(c(keep_vars, event_vars))
  bl_vars <- names(data)[!startsWith(names(data), "AV")]
  all_vars <- unique(c(bl_vars, keep_vars))
  data[, ..all_vars]
}
