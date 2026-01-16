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

create_lags <- function(data, covs) {
  # sort data for lead/lag
  setorder(data, id, time)

  # Lags for trt, covariates, death
  tv_vars <- c(covs, "A", "D")
  time_points <- length(unique(data$time)) - 1
  for (t in 1:time_points) {
    for (var in tv_vars) {
      lag_t <- paste0("lag", t, "_", var)
      data[, (lag_t) := shift(get(var), t, fill = 0), by = id]
    }
  }

  # lags for at C, N, and Y
  for (t in 1:time_points) {
    for (var in c("C", "N", "Y")) {
      lag_t <- paste0("lag", t, "_", var)
      data[, (lag_t) := shift(get(var), t, fill = 1), by = id]
    }
  }

  data
}

my_scale <- function(x) {
  (x - mean(x, na.rm = T)) / sd(x, na.rm = T)
}

remove_missing_bl <- function(data, bl_covs, covs) {
  bl_covs <- c(bl_covs, paste0("AV1_", covs))
  data[rowSums(is.na(data[, ..bl_covs])) == 0, ]
}
