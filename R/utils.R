transform_ms <- function(visit, data) {
  data[[paste0(visit, "_3MS_OverallScore_Ph")]] <-
    data[[paste0(visit, "_3MS_OverallScore_Ph")]] / 0.74

  ifelse(
    is.na(data[[paste0(visit, "_3MS_OverallScore")]]) &
      !is.na(data[[paste0(visit, "_3MS_OverallScore_Ph")]]),
    data[[paste0(visit, "_3MS_OverallScore_Ph")]],
    data[[paste0(visit, "_3MS_OverallScore")]]
  )
}

create_lags <- function(data, vars, fill) {
  setorder(data, id, time)

  time_points <- length(unique(data$time)) - 1
  lags <- seq_len(time_points)

  # Generate lags
  lag_names_0 <- as.vector(outer(paste0("lag", lags, "_"), vars, paste0))
  data[,
    (lag_names_0) := unlist(lapply(.SD, shift, n = lags, fill = fill), recursive = FALSE),
    by = id,
    .SDcols = vars
  ]

  data
}

my_scale <- function(x) {
  (x - mean(x, na.rm = TRUE)) / sd(x, na.rm = TRUE)
}

remove_missing_bl <- function(data, bl_covs, covs) {
  bl_covs <- c(bl_covs, paste0("AV1_", covs))
  data[rowSums(is.na(data[, ..bl_covs])) == 0, ]
}

rename_variables <- function(data, exposure, cens, compete, outcome) {
  # rename id variable to id
  setnames(data, "shared_monash_id", "id", skip_absent = TRUE)

  # set exposure to "A"
  exposure_vars <- grep(exposure, names(data), value = TRUE)
  setnames(data, exposure_vars, gsub(exposure, "A", exposure_vars))

  # set outcome names to Y
  outcome_vars <- grep(paste0(outcome, "$"), names(data), value = TRUE)
  setnames(data, outcome_vars, gsub(outcome, "Y", outcome_vars))

  # set compete names to D
  compete_vars <- grep(compete, names(data), value = TRUE)
  setnames(data, compete_vars, gsub(compete, "D", compete_vars))

  # set censoring names to C
  cens_vars <- grep(cens, names(data), value = TRUE)
  setnames(data, cens_vars, gsub(cens, "C", cens_vars))
}
