# Proportion of participants with any missing data before censoring
missing_data_table <- function(
  data,
  baseline_covs,
  time_varying_covs,
  max_follow_up = 11
) {
  visits <- c(1, 3:max_follow_up)
  n <- nrow(data)

  # Baseline covariates: proportion with NA
  bl_missing <- vapply(baseline_covs, function(cov) {
    mean(is.na(data[[cov]]))
  }, numeric(1))

  # Time-varying covariates: proportion with NA at any uncensored visit
  tv_missing <- vapply(time_varying_covs, function(cov) {
    any_missing <- rep(FALSE, n)
    for (k in visits) {
      col <- paste0("AV", k, "_", cov)
      dsr <- paste0("AV", k, "_DSR")
      if (col %in% names(data) && dsr %in% names(data)) {
        attended <- !is.na(data[[dsr]])
        any_missing <- any_missing | (attended & is.na(data[[col]]))
      }
    }
    mean(any_missing)
  }, numeric(1))

  data.table(
    covariate = c(baseline_covs, time_varying_covs),
    prop_missing = c(bl_missing, tv_missing)
  )
}
