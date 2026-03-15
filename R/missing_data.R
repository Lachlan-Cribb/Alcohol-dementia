# Impute missing values for covariates
# - cog_covs: only impute INTERMITTENTLY missing (values with future observations)
# - all other bl_covs/covs: impute ALL missing values
impute <- function(
  data,
  exposures,
  bl_covs,
  covs,
  m = 2,
  iter = 2,
  method = "cart",
  id_col = "shared_monash_id"
) {
  # Cognitive covariates require special handling (intermittent missing only)
  cog_covs <- c("MMSE", "SDMT", "COWAT", "HVLT4")

  # Create indices marking which cog_cov cells are intermittently missing
  data_with_indices <- identify_intermittent_missing(data, cog_covs, id_col)

  # Ensure consistent row order for safe positional indexing later
  setorderv(data_with_indices, id_col)

  # MI
  imp_list <- MI(data_with_indices, exposures, bl_covs, covs, m, iter, method, id_col)

  # Build patterns to identify imputed columns by type
  cog_pattern <- paste0("(", paste(cog_covs, collapse = "|"), ")$")
  exp_pattern <- paste0("(", paste(exposures, collapse = "|"), ")$")
  bl_cov_pattern <- paste0("(", paste(bl_covs, collapse = "|"), ")$")
  cov_pattern <- paste0("(", paste(covs, collapse = "|"), ")$")
  all_cov_pattern <- paste(exp_pattern, bl_cov_pattern, cov_pattern, sep = "|")

  # Identify cog columns (have _Impute indices)
  impute_index_cols <- grep("_Impute$", names(data_with_indices), value = TRUE)
  cog_cols <- sub("_Impute$", "", impute_index_cols)

  # Apply imputed values back to original data
  imputed <- lapply(imp_list, \(imp_data) {
    result <- copy(data_with_indices)

    # Identify non-cog columns that were imputed
    all_imputed_cols <- grep(all_cov_pattern, names(imp_data), value = TRUE)
    non_cog_cols <- all_imputed_cols[!grepl(cog_pattern, all_imputed_cols)]

    # For cog_covs: only fill INTERMITTENTLY missing (where _Impute == 1)
    for (var in cog_cols) {
      impute_idx <- paste0(var, "_Impute")
      rows_to_fill <- result[[impute_idx]] == 1 & is.na(result[[var]])
      result[rows_to_fill, (var) := imp_data[rows_to_fill, get(var)]]
    }

    # For non-cog variables: fill ALL missing values
    for (var in non_cog_cols) {
      rows_to_fill <- is.na(result[[var]])
      result[rows_to_fill, (var) := imp_data[rows_to_fill, get(var)]]
    }

    # Remove _Impute index columns (no longer needed)
    result[, .SD, .SDcols = !patterns("_Impute")]
  })

  if (length(imputed) == 1L) {
    imputed[[1L]]
  } else {
    imputed
  }
}

# Identify cells with INTERMITTENT missing values (missing with future observations)
# Returns data with _Impute index columns: TRUE if cell should be imputed, FALSE otherwise
identify_intermittent_missing <- function(data, covs, id_col = "shared_monash_id") {
  # Get all columns for all covariates
  cov_cols <- unlist(lapply(covs, \(cov) {
    grep(paste0("_", cov, "$"), names(data), value = TRUE)
  }))

  # Reshape cov vars to long format
  long <- melt(
    data[, .SD, .SDcols = c(id_col, cov_cols)],
    measure.vars = cov_cols,
    id.vars = id_col,
    variable.name = "var_visit",
    value.name = "value"
  )

  # Extract visit number (BL = 0, AV1 = 1, etc.)
  long[, visit_num := gsub("_.*|AV", "", var_visit)]
  long[, visit_num := as.numeric(sub("BL", "0", visit_num))]

  # Check if ANY cov is non-missing at each participant-visit
  any_obs <- long[, .(any_obs = any(!is.na(value))), by = c(id_col, "visit_num")]
  setorderv(any_obs, c(id_col, "visit_num"))

  # Mark visits as intermittent if ANY future cog observation exists
  # (reverse cumsum counts non-missing visits from the end)
  any_obs[,
    has_future_cog_obs := rev(cumsum(rev(any_obs))) > 0,
    by = id_col
  ]

  # Build mapping from visit_num to column prefixes (BL, AV1, AV2, etc.)
  visit_prefix_map <- unique(long[, .(
    visit_num,
    prefix = sub("_[^_]+$", "", var_visit)
  )])
  setkey(visit_prefix_map, visit_num)

  # Reshape to wide: one column per visit
  wide <- dcast(any_obs, paste0(id_col, " ~ visit_num"), value.var = "has_future_cog_obs")
  visit_cols <- setdiff(names(wide), id_col)

  # Create _Impute columns for each original cov column
  # Each cov at each visit gets the same has_future_cog_obs flag
  indices <- data.table(wide[[id_col]])
  setnames(indices, id_col)

  for (cov in covs) {
    for (v in visit_cols) {
      prefix <- visit_prefix_map[.(as.numeric(v)), prefix]
      impute_col <- paste0(prefix, "_", cov, "_Impute")
      indices[, (impute_col) := wide[[v]]]
    }
  }

  # Merge indices back into original data
  merge(data, indices, by = id_col)
}

# Run multiple imputation using MICE
# Returns list of m imputed datasets (or single dataset if m = 1)
MI <- function(data, exposures, bl_covs, covs, m, iter, method, id_col = "shared_monash_id") {
  # Build inclusion pattern for imputation variables
  inclusion_pattern <- paste(
    paste0(exposures, collapse = "|"),
    paste0("(", paste(bl_covs, collapse = "|"), ")$"),
    paste0("(", paste(covs, collapse = "|"), ")$"),
    "_Dementia$",
    id_col,
    sep = "|"
  )
  to_include <- grep(inclusion_pattern, names(data), value = TRUE)

  # Exclude problematic variables:
  # - Redundant event variables (DSR, standalone Cancer/CVD)
  # - AV11 cognitive vars (sparse at final visit)
  # - Early dementia events (AV1-3, very few events)
  exclusion_pattern <- paste(
    "DSR|^Cancer$|^CVD_protocol$|AV11_Cancer|AV11_CVD_protocol",
    "AV11_SDMT|AV11_COWAT|AV11_MMSE|AV11_HVLT4",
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

  # Run MICE
  mice_out <- mice(
    data_imp,
    m = m,
    method = method,
    predictorMatrix = predmat,
    maxit = iter
  )
  write.csv(mice_out$loggedEvents, "logs/loggedevents.csv")

  # Extract completed datasets
  completed <- complete(mice_out, "all")

  # Merge imputed columns back with non-imputed columns
  non_imputed_cols <- setdiff(names(data), to_include)
  non_imputed_cols <- c(id_col, non_imputed_cols)
  data_merge <- data[, non_imputed_cols, with = FALSE]

  lapply(completed, \(imp) {
    result <- merge(data_merge, imp, by = id_col)
    # Ensure consistent row order for safe positional indexing
    setorderv(result, id_col)
    result
  })
}

# Pool estimates across imputations using Rubin's rules
pool_rubin <- function(data) {
  # Count number of imputations
  m <- nrow(data[time == 1 & estimand == "EY1" & exposure == first(exposure)])
  # Input validation
  if (m == 1) {
    return(data)
  }
  if (any(data$estimate <= 0)) {
    stop("All estimates must be positive for log-scale pooling")
  }

  method_val <- unique(data$method)

  # Pool within each (exposure, time, estimand) group
  pooled <- data[,
    {
      # Transform to log scale
      log_est <- log(estimate)
      log_var <- (se / estimate)^2 # delta method: Var(log(X)) ≈ Var(X)/E[X]^2

      # Rubin's rules on log scale
      Q_bar <- mean(log_est) # pooled log estimate
      U_bar <- mean(log_var) # within-imputation variance
      B <- var(log_est) # between-imputation variance
      T_total <- U_bar + (1 + 1 / m) * B # total variance
      estimate_pooled <- exp(Q_bar)

      # CIs based on normal distribution
      conf_low <- exp(Q_bar - 1.96 * sqrt(T_total))
      conf_high <- exp(Q_bar + 1.96 * sqrt(T_total))

      list(
        method = method_val,
        time = time[1],
        estimand = estimand[1],
        estimate = estimate_pooled,
        conf_low = conf_low,
        conf_high = conf_high
      )
    },
    by = .(exposure, time, estimand)
  ]

  # Order by time, then estimand (EYA, EY1, RR)
  estimand_order <- c("EYA", "EY1", "RR")
  pooled[, estimand := factor(estimand, levels = estimand_order)]
  setorder(pooled, exposure, time, estimand)
  pooled[, estimand := as.character(estimand)]

  pooled[]
}
