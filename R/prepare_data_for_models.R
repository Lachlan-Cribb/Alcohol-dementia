prepare_for_est <- function(
  data,
  exposure,
  cens,
  compete,
  outcome,
  time_fixed_covs,
  time_varying_covs,
  id_col = "shared_monash_id"
) {
  # rename id variable to id
  setnames(data, id_col, "id", skip_absent = TRUE)

  # set exposure to "A"
  exposure_vars <- grep(exposure, names(data), value = TRUE, fixed = TRUE)
  setnames(data, exposure_vars, sub(exposure, "A", exposure_vars, fixed = TRUE))

  # set outcome names to Y
  outcome_vars <- grep(paste0("^AV[0-9]+_", outcome, "$"), names(data), value = TRUE)
  setnames(data, outcome_vars, sub(outcome, "Y", outcome_vars, fixed = TRUE))

  # set compete names to D
  compete_vars <- grep(compete, names(data), value = TRUE, fixed = TRUE)
  setnames(data, compete_vars, sub(compete, "D", compete_vars, fixed = TRUE))

  # set censoring names to C
  cens_vars <- grep(cens, names(data), value = TRUE, fixed = TRUE)
  setnames(data, cens_vars, sub(cens, "C", cens_vars, fixed = TRUE))

  # rename BL smoking variable for consistency
  setnames(data, "BL_SmHisCurrent", "BL_SmkStatus")

  # rename BL to AV0 for time-varying covariates
  for (cov in time_varying_covs) {
    av0_var <- paste0("AV0_", cov)
    bl_var <- paste0("BL_", cov)
    if (bl_var %in% names(data)) {
      setnames(data, bl_var, av0_var)
    }
  }

  # rename AV*_X to X_*
  setnames(data, names(data), sub("^AV([0-9]+)_(.+)$", "\\2_\\1", names(data)))

  # drop unneeded variables
  cens_vars <- grep("^C_[0-9]", names(data), value = TRUE)
  to_keep <- paste(
    "^id$|^A_|^D_|^Y_",
    paste0("^", cens_vars, "$", collapse = "|"),
    paste0("^", time_fixed_covs, "$", collapse = "|"),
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
  outcome_times <- as.integer(sub(
    "^Y_([0-9]+)$",
    "\\1",
    grep("^Y_[0-9]+$", names(data), value = TRUE)
  ))
  compete_times <- as.integer(sub(
    "^D_([0-9]+)$",
    "\\1",
    grep("^D_[0-9]+$", names(data), value = TRUE)
  ))
  for (k in intersect(outcome_times, compete_times)) {
    d_var <- paste0("D_", k)
    y_var <- paste0("Y_", k)
    data[get(d_var) == 1, (y_var) := 0]
  }

  data[]
}
