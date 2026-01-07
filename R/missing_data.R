# Impute missing values for intermittently missing covariates
impute_intermittent <- function(data, bl_covars, tv_covars) {
  for (var in tv_covars) {
    # get column names for this covariate
    cols <- grep(paste0("_", var, "$"), names(data), value = TRUE)

    # stack covariate in long format
    long <- melt(
      data[, .SD, .SDcols = c("shared_monash_id", cols)],
      measure.vars = cols,
      id.vars = "shared_monash_id",
      variable.name = "visit",
      value.name = "value"
    )

    # extract visit number for ordering
    long[,
      visit_num := ifelse(
        grepl("BL_", visit),
        0,
        as.numeric(gsub("\\D", "", visit))
      )
    ]
    setorder(long, shared_monash_id, visit_num)

    # for each participant, check if any future non-missing values exist
    long[,
      has_future_obs := rev(cumsum(!is.na(rev(value)))) > 0,
      by = "shared_monash_id"
    ]

    # Impute only where future observations exist
    long <- long[has_future_obs == 1, ]
    long_imp <- MI(long, exposure, bl_covars, tv_covars, )

    # reshape back to wide
    wide <- dcast(long, shared_monash_id ~ visit, value.var = "value")

    # update original data
    data[wide, (cols) := mget(cols), on = "shared_monash_id"]
  }

  data
}

MI <- function(
  data,
  exposure,
  bl_covars,
  tv_covars,
  m,
  iter,
  method
) {
  # Variables to include in imputation
  to_include <- grep(
    paste(
      exposure,
      paste0(bl_covars, collapse = "|"),
      paste0(tv_covars, collapse = "|"),
      "_Dementia$",
      sep = "|"
    ),
    names(data),
    value = TRUE
  )
  to_include <- to_include[-grep("DSR|^Cancer$|^CVD_protocol$", to_include)]

  # Variables to ignore in imputation
  exclude <- setdiff(names(data), to_include)

  # MICE predictor matrix
  predmat <- quickpred(data, mincor = 0)
  predmat[exclude, ] <- 0
  predmat[, exclude] <- 0

  # Fit MICE model
  mice_out <- mice(data, m = m, method = method, predictorMatrix = predmat)
  print(mice_out$LoggedEvents)
  complete(mice_out, "all")
}
