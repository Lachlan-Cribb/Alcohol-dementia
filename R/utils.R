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
  lag_names_0 <- as.vector(outer(paste0("lag", lags, "_"), vars, paste0))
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

  # Create lags for each covariate based on lags specification
  for (i in seq_along(hist_spec$covs)) {
    cov <- hist_spec$covs[i]
    n_lags <- hist_spec$lags[i]

    if (n_lags > 0 && cov %in% names(data)) {
      lag_names <- paste0("lag", seq_len(n_lags), "_", cov)
      data[,
        (lag_names) := unlist(
          lapply(.SD, shift, n = seq_len(n_lags), fill = 0),
          recursive = FALSE
        ),
        by = id_col,
        .SDcols = cov
      ]
    }
  }

  # Create cumsum variables
  if (!is.null(hist_spec$cumsum)) {
    for (cov in hist_spec$cumsum) {
      if (cov %in% names(data)) {
        new_name <- paste0("cumsum_", cov)
        data[, (new_name) := cumsum(get(cov)), by = id_col]
      }
    }
  }

  # Create cumavg variables
  if (!is.null(hist_spec$cumavg)) {
    for (cov in hist_spec$cumavg) {
      if (cov %in% names(data)) {
        new_name <- paste0("cumavg_", cov)
        data[, (new_name) := cumsum(get(cov)) / seq_len(.N), by = id_col]
      }
    }
  }

  invisible(data)
}

# Function to remove redundant lags during ICE sequence
remove_redundant_lags <- function(data, hist_spec, iter, final_time) {
  remaining_times <- final_time - iter
  lag_depth <- stats::setNames(hist_spec$lags, hist_spec$covs)
  summary_types <- list(
    cumsum = if (is.null(hist_spec$cumsum)) character(0) else hist_spec$cumsum,
    cumavg = if (is.null(hist_spec$cumavg)) character(0) else hist_spec$cumavg
  )
  cols_to_remove <- character(0)

  for (cov in hist_spec$covs) {
    n_lags <- lag_depth[[cov]]

    if (isTRUE(n_lags > 0)) {
      redundant_lags <- seq_len(n_lags)[seq_len(n_lags) >= remaining_times]
      cols_to_remove <- c(cols_to_remove, paste0("lag", redundant_lags, "_", cov))
    }

    history_is_reconstructible <- cov %in% names(data) && isTRUE(n_lags >= remaining_times - 1)

    if (!history_is_reconstructible) {
      next
    }

    for (summary_name in names(summary_types)) {
      if (cov %in% summary_types[[summary_name]]) {
        cols_to_remove <- c(cols_to_remove, paste0(summary_name, "_", cov))
      }
    }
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

remove_missing_bl <- function(data, bl_covs, covs) {
  bl_covs <- c(bl_covs, paste0("AV1_", covs))
  data[rowSums(is.na(data[, ..bl_covs])) == 0, ]
}
