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

create_lags <- function(data, vars_fill_0, vars_fill_1) {
  setorder(data, id, time)

  time_points <- length(unique(data$time)) - 1
  lags <- seq_len(time_points)

  # Generate lags for fill=0 vars
  lag_names_0 <- as.vector(outer(paste0("lag", lags, "_"), vars_fill_0, paste0))
  data[,
    (lag_names_0) := unlist(lapply(.SD, shift, n = lags, fill = 0), recursive = FALSE),
    by = id,
    .SDcols = vars_fill_0
  ]

  # Generate all lags for fill=1 vars
  lag_names_1 <- as.vector(outer(paste0("lag", lags, "_"), vars_fill_1, paste0))
  data[,
    (lag_names_1) := unlist(lapply(.SD, shift, n = lags, fill = 1), recursive = FALSE),
    by = id,
    .SDcols = vars_fill_1
  ]

  data
}

my_scale <- function(x) {
  (x - mean(x, na.rm = T)) / sd(x, na.rm = T)
}

remove_missing_bl <- function(data, bl_covs, covs) {
  bl_covs <- c(bl_covs, paste0("AV1_", covs))
  data[rowSums(is.na(data[, ..bl_covs])) == 0, ]
}
