apply_criteria <- function(data, end_of_follow_up) {
  # merge in total weekly alcohol at baseline
  alc_data <- total_weekly_alcohol(data, end_of_follow_up)
  alc_data <- alc_data[, list(shared_monash_id, BL_Alc_Total)]
  data <- merge(data, alc_data, by = "shared_monash_id")

  # apply criteria
  data <- data[
    BL_Alc_Total > 16.8 &
      BL_Alc == 1 &
      AgeAtRand <= 80 &
      AV1_Death == 0
  ]

  # drop total alcohol variable (added back in later)
  data[, BL_Alc_Total := NULL]
  data[]
}

apply_criteria_upper <- function(data, end_of_follow_up) {
  # merge in total weekly alcohol at baseline
  alc_data <- total_weekly_alcohol_upper(data, end_of_follow_up)
  alc_data <- alc_data[, list(shared_monash_id, BL_Alc_Total)]
  data <- merge(data, alc_data, by = "shared_monash_id")

  # apply criteria
  data <- data[
    BL_Alc_Total > 16.8 &
      BL_Alc == 1 &
      AgeAtRand <= 80 &
      AV1_Death == 0
  ]

  # drop total alcohol variable (added back in later)
  data[, BL_Alc_Total := NULL]
  data[]
}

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

  time_points <- length(unique(data$time))
  lags <- seq_len(time_points)

  # Generate lags
  lag_names_0 <- unlist(lapply(vars, \(var) paste0("lag", lags, "_", var)))
  data[,
    (lag_names_0) := unlist(lapply(.SD, shift, n = lags, fill = fill), recursive = FALSE),
    by = id,
    .SDcols = vars
  ]

  data
}

# Generate covariate histories for time-varying covariates
gen_history <- function(data, hist_spec, id_col = "id", time_col = "time") {
  setorderv(data, c(id_col, time_col))

  # For certain covariates, represent the raw long-format value using the prior visit
  # For covariates that may be affected by treatment at same visit
  lags_only_covs <- character(0)
  if (!is.null(hist_spec$lags_only)) {
    lags_only_covs <- intersect(hist_spec$lags_only, names(data))
  }
  if (length(lags_only_covs) > 0) {
    data[,
      (lags_only_covs) := lapply(.SD, shift, n = 1, fill = 0),
      by = id_col,
      .SDcols = lags_only_covs
    ]
  }

  # Create lags for each covariate based on history specification
  for (i in seq_along(hist_spec$covs)) {
    cov <- hist_spec$covs[i]
    n_lags <- hist_spec$lags[i]

    if (n_lags > 0) {
      data[,
        (paste0("lag", 1:n_lags, "_", cov)) := shift(get(cov), n = 1:n_lags, fill = 0),
        by = id_col
      ]
    }
  }

  # Create cumavg variables
  if (!is.null(hist_spec$lags_only)) {
    # ignore time 0 (filled values only) for lagged covs
    if (!is.null(hist_spec$cumavg)) {
      for (cov in hist_spec$cumavg) {
        if (cov %in% lags_only_covs) {
          new_name <- paste0("cumavg_", cov)
          data[time > 0, (new_name) := cumsum(get(cov)) / seq_len(.N), by = id_col]
        } else {
          new_name <- paste0("cumavg_", cov)
          data[, (new_name) := cumsum(get(cov)) / seq_len(.N), by = id_col]
        }
      }
    }
  } else {
    if (!is.null(hist_spec$cumavg)) {
      for (cov in hist_spec$cumavg) {
        new_name <- paste0("cumavg_", cov)
        data[, (new_name) := cumsum(get(cov)) / seq_len(.N), by = id_col]
      }
    }
  }

  invisible(data)
}

# Remove finite-history terms that have already been integrated out
remove_redundant_lags <- function(data, hist_spec, iter, final_time) {
  # final_time is retained for call-site compatibility.
  cols_to_remove <- character(0)

  for (i in seq_along(hist_spec$covs)) {
    cov <- hist_spec$covs[i]
    n_lags <- hist_spec$lags[i]
    finite_history_terms <- c(cov, paste0("lag", seq_len(n_lags), "_", cov))
    remaining_depth <- max(n_lags + 1 - iter, 0)
    keep_terms <- head(finite_history_terms, remaining_depth)
    cols_to_remove <- c(cols_to_remove, setdiff(finite_history_terms, keep_terms))
  }

  cols_to_remove <- intersect(unique(cols_to_remove), names(data))
  if (length(cols_to_remove) > 0) {
    data[, (cols_to_remove) := NULL]
  }

  invisible(data)
}

my_scale <- function(x) {
  (x - mean(x, na.rm = TRUE)) / sd(x, na.rm = TRUE)
}

remove_missing_bl <- function(data, time_fixed_covs, covs) {
  time_fixed_covs <- c(time_fixed_covs, paste0("AV1_", covs))
  data[rowSums(is.na(data[, ..time_fixed_covs])) == 0, ]
}
