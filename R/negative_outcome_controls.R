## Study withdrawal negative outcome control
make_withdrawal_indicator <- function(
  data,
  max_follow_up,
  id_col = "shared_monash_id"
) {
  visits <- follow_up_visits(max_follow_up)
  visit_data <- fread(file.path(data_dir, "SectionH1_Visits_XT06_v1.csv"))

  for (k in visits) {
    prefix <- paste0("AV", k, "_")
    withdrawal_var <- paste0(prefix, "Withdrawn")
    possible_var <- paste0(prefix, "Possible")
    withdrawal_var_cens <- paste0(prefix, "Withdrawn_Cens")

    visit_data[,
      (withdrawal_var) := fcase(
        get(possible_var) %in% c(3, 7),
        1L,
        default = 0L
      )
    ]

    # no censoring
    visit_data[, (withdrawal_var_cens) := 0L]

    # make withdrawal absorbing
    if (k > 1) {
      withdrawal_var_prev <- paste0("AV", prev_visit(k), "_Withdrawn")
      visit_data[,
        (withdrawal_var) := fcase(
          get(withdrawal_var_prev) == 1L,
          1L,
          default = get(withdrawal_var)
        )
      ]
    }
  }

  # select out withdrawal vars and merge into main data
  withdrawal_vars <- grep("^AV.*_Withdrawn(_Cens)?$", names(visit_data), value = TRUE)
  visit_data <- visit_data[, .SD, .SDcols = c(id_col, withdrawal_vars)]
  data <- merge(data, visit_data, by = id_col, all.x = TRUE, sort = FALSE)

  # add indicators for competing events
  data <- add_competing_event(data, "Withdrawn", max_follow_up = max_follow_up)
  data[]
}

# Impute missing values for exposures and covariates
impute_noc <- function(
  data,
  exposures,
  time_fixed_covs,
  covs,
  m,
  iter = 10,
  method = "cart",
  id_col = "shared_monash_id"
) {
  # Build inclusion pattern for imputation variables
  inclusion_pattern <- paste(
    paste0(exposures, collapse = "|"),
    paste0("(", paste(time_fixed_covs, collapse = "|"), ")$"),
    paste0("(", paste(covs, collapse = "|"), ")$"),
    "_Dementia$",
    "_Withdrawn$",
    id_col,
    sep = "|"
  )
  to_include <- grep(inclusion_pattern, names(data), value = TRUE)

  # Exclude problematic variables:
  # - Redundant event variables (DSR, standalone Cancer/CVD)
  # - Early dementia events (AV1-3, very few events)
  exclusion_pattern <- paste(
    "DSR|^Cancer$|^CVD_protocol$",
    "AV1_Dementia|AV2_Dementia|AV3_Dementia",
    sep = "|"
  )
  to_include <- to_include[!grepl(exclusion_pattern, to_include)]

  # Prepare imputation dataset
  data_imp <- data[, to_include, with = FALSE]

  # Build MICE predictor matrix
  predmat <- quickpred(data_imp, mincor = 0)
  predmat[id_col, ] <- 0
  predmat[, id_col] <- 0

  ## Four year "moving time window" for visit-indexed variables
  vars <- rownames(predmat)
  exposure_vars <- grep(
    paste0("^(BL|AV[0-9]+)_(", paste(exposures, collapse = "|"), ")$"),
    vars,
    value = TRUE
  )
  outcome_vars <- grep(
    paste(
      "^AV[0-9]+_Dementia$",
      "^(BL|AV[0-9]+)_(SDMT|MMSE|HVLT4|COWAT)$",
      sep = "|"
    ),
    vars,
    value = TRUE
  )

  # implement moving time window
  visit_names <- c("BL", paste0("AV", seq_len(end_of_follow_up + 1)))
  visit_times <- seq_along(visit_names) - 1L
  visit_vars <- vars[grepl("^(BL|AV[0-9]+)_", vars)]
  visit_var_names <- sub("_.*$", "", visit_vars)

  for (i in seq_along(visit_names)) {
    window_start <- min(max(visit_times[i] - 2L, 0L), max(max(visit_times) - 3L, 0L))
    allowed_visits <- visit_names[visit_times %in% window_start:(window_start + 3L)]
    disallowed_visits <- setdiff(visit_names, allowed_visits)

    predmat[
      visit_vars[visit_var_names == visit_names[i]],
      visit_vars[visit_var_names %in% disallowed_visits]
    ] <- 0
  }

  # Withdrawal should not predict future missingness, but can inform current/prior imputations.
  withdrawal_vars <- grep("^AV[0-9]+_Withdrawn$", vars, value = TRUE)

  for (withdrawal_var in withdrawal_vars) {
    withdrawal_time <- visit_times[visit_names == sub("_.*$", "", withdrawal_var)]
    future_visit_names <- visit_names[visit_times > withdrawal_time]

    predmat[
      visit_vars[visit_var_names %in% future_visit_names],
      withdrawal_var
    ] <- 0
  }

  # use all exposure terms for predicting outcomes and vice versa
  predmat[outcome_vars, exposure_vars] <- 1
  predmat[exposure_vars, outcome_vars] <- 1

  # Run MICE
  mice_out <- mice(
    data_imp,
    m = m,
    method = method,
    predictorMatrix = predmat,
    maxit = iter
  )
  print(mice_out$loggedEvents)

  # Extract completed datasets
  completed <- complete(mice_out, "all")

  # Merge imputed columns back with non-imputed columns
  non_imputed_cols <- setdiff(names(data), to_include)
  non_imputed_cols <- c(id_col, non_imputed_cols)
  data_merge <- data[, non_imputed_cols, with = FALSE]

  merge_completed <- function(data, imp) {
    result <- merge(data, as.data.table(imp), by = id_col)
    setorderv(result, id_col)
    result
  }

  if (length(completed) == 1) {
    merge_completed(data_merge, completed[[1]])
  } else {
    lapply(completed, merge_completed, data = data_merge)
  }
}
