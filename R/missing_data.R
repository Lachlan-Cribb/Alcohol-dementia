# Impute missing values for exposures and covariates
impute <- function(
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

# Pool estimates across imputations using Rubin's rules
pool_rubin <- function(data) {
  if (is.null(data$se)) {
    # Pool within each (exposure, time, estimand) group
    pooled <- data[,
      {
        estimate_pooled <- mean(estimate)

        .(
          method = first(method),
          estimate = estimate_pooled
        )
      },
      by = .(exposure, outcome, time, estimand)
    ]
  } else {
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
        T_total <- U_bar + (1 + 1 / .N) * B # total variance
        estimate_pooled <- exp(Q_bar)
        se_pooled <- estimate_pooled * sqrt(T_total)

        # CIs based on normal distribution
        conf_low <- exp(Q_bar - 1.96 * sqrt(T_total))
        conf_high <- exp(Q_bar + 1.96 * sqrt(T_total))

        .(
          method = first(method),
          estimate = estimate_pooled,
          se = se_pooled,
          conf_low = conf_low,
          conf_high = conf_high
        )
      },
      by = .(exposure, outcome, time, estimand)
    ]

    # Order by time, then estimand (EYA, EY1, RR)
    estimand_order <- c("EYA", "EY1", "RR")
    pooled[, estimand := factor(estimand, levels = estimand_order)]
    setorder(pooled, exposure, time, estimand)
    pooled[, estimand := as.character(estimand)]

    pooled[]
  }
}
