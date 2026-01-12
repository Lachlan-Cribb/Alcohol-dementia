# Impute missing values for intermittently missing covariates

impute_intermittent <- function(
  data,
  exposures,
  bl_covs,
  covs,
  m = 2,
  iter = 2,
  method = "cart"
) {
  # Get indices for where to impute
  data_impute_indices <- identify_intermittent_missing(data, covs)
  # Do multiple imputation
  imp_list <- MI(data_impute_indices, exposures, bl_covs, covs, m, iter, method)
  # Replace intermittently missing values with imputation
  cols_to_fill <- sub(
    "_Impute",
    "",
    grep("_Impute$", names(data_impute_indices), value = TRUE)
  )

  imputed <- lapply(imp_list, \(imp_data) {
    result <- copy(data_impute_indices)
    for (var in cols_to_fill) {
      impute_idx <- paste0(var, "_Impute")
      rows_to_fill <- result[[impute_idx]] == 1 & is.na(result[[var]])
      result[rows_to_fill, (var) := imp_data[rows_to_fill, get(var)]]
    }
    # Remove index variables (no longer needed)
    result[, .SD, .SDcols = !patterns("_Impute")]
  })

  imputed
}

# first, identify cells with intermittent missing
identify_intermittent_missing <- function(data, covs) {
  get_impute_indices <- function(data, cov) {
    # get column names for this covariate
    cols <- grep(paste0("_", cov, "$"), names(data), value = TRUE)
    # stack covariate in long format
    long <- melt(
      data[, .SD, .SDcols = c("shared_monash_id", cols)],
      measure.vars = cols,
      id.vars = "shared_monash_id",
      variable.name = "visit",
      value.name = "value"
    )
    # extract visit number for ordering
    long[, visit_num := gsub("_.*|AV", "", visit)]
    long[, visit_num := as.numeric(sub("BL", "0", visit_num))]
    setorder(long, shared_monash_id, visit_num)

    # for each participant, check if any future non-missing values exist
    long[,
      has_future_obs := rev(cumsum(!is.na(rev(value)))) > 0,
      by = "shared_monash_id"
    ]

    # reshape back to wide
    wide <- dcast(
      long,
      shared_monash_id ~ visit_num,
      value.var = "has_future_obs"
    )
    prefices <- sub("_.*$", "", cols)
    setnames(
      wide,
      c("shared_monash_id", paste0(prefices, "_", cov, "_Impute"))
    )
    wide
  }

  # get impute indices for each covariate and merge
  indices <- Reduce(
    function(x, y) {
      merge(x, y, by = "shared_monash_id", all = TRUE)
    },
    lapply(covs, \(.x) {
      get_impute_indices(data, .x)
    })
  )

  # merge result back into original data
  data <- merge(data, indices, by = "shared_monash_id")

  data
}

MI <- function(
  data,
  exposures,
  bl_covs,
  covs,
  m,
  iter,
  method
) {
  # Variables to include in imputation
  to_include <- grep(
    paste(
      paste0(exposures, collapse = "|"),
      paste0(paste0(bl_covs, "$"), collapse = "|"),
      paste0(paste0(covs, "$"), collapse = "|"),
      "_Dementia$",
      "_Cind$",
      "shared_monash_id",
      sep = "|"
    ),
    names(data),
    value = TRUE
  )
  # exclude redundant event vars, AV2 and AV11 cog vars, and AV10 smoking (sparse)
  to_include <- to_include[
    -grep(
      "DSR|^Cancer$|^CVD_protocol$|AV11_Cancer|AV11_CVD_protocol",
      to_include
    )
  ]
  to_include <- to_include[
    -grep("AV2_SDMT|AV2_COWAT|AV2_MMSE|AV2_HVLT4", to_include)
  ]
  to_include <- to_include[
    -grep("AV11_SDMT|AV11_COWAT|AV11_MMSE|AV11_HVLT4", to_include)
  ]
  to_include <- to_include[
    -grep(
      "AV1_Dementia|AV1_Cind|AV2_Dementia|AV2_Cind|AV3_Dementia|AV3_Cind",
      to_include
    )
  ]
  to_include <- to_include[-grep("AV10_SmkStatus", to_include)]

  # dataset for imputation
  data_imp <- data[, to_include, with = FALSE]

  # MICE predictor matrix
  predmat <- quickpred(data_imp, mincor = 0)
  # ignore ID
  predmat["shared_monash_id", ] <- 0
  predmat[, "shared_monash_id"] <- 0

  # fit MICE model
  mice_out <- mice(
    data_imp,
    m = m,
    method = method,
    predictorMatrix = predmat,
    maxit = iter
  )
  write.csv(mice_out$LoggedEvents, "logs/loggedevents.csv")
  mice_out <- complete(mice_out, "all")
  #dataset for merging
  data_merge <- data[,
    !to_include[-grep("shared_monash_id", to_include)],
    with = FALSE
  ]
  lapply(mice_out, \(.x) merge(data_merge, .x, by = "shared_monash_id"))
}
