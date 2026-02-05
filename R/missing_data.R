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
      "shared_monash_id",
      sep = "|"
    ),
    names(data),
    value = TRUE
  )
  # exclude redundant event vars, AV11 cog vars, and AV10 smoking (sparse)
  to_include <- to_include[
    -grep(
      "DSR|^Cancer$|^CVD_protocol$|AV11_Cancer|AV11_CVD_protocol",
      to_include
    )
  ]
  to_include <- to_include[-grep("AV11_SDMT|AV11_COWAT|AV11_MMSE|AV11_HVLT4", to_include)]
  # exclude early dementia vars (very few events)
  to_include <- to_include[-grep("AV1_Dementia|AV2_Dementia|AV3_Dementia", to_include)]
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
  print(mice_out$loggedEvents)
  mice_out <- complete(mice_out, "all")
  #dataset for merging
  data_merge <- data[, !to_include[-grep("shared_monash_id", to_include)], with = FALSE]
  lapply(mice_out, \(.x) merge(data_merge, .x, by = "shared_monash_id"))
}
