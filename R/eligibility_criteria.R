apply_eligibility <- function(data, bl_covs, covs) {
  covs <- paste0("AV1_", covs)
  bl_covs <- c(bl_covs, covs)
  data <- data[
    BL_Alc_Total >= 21 &
      BL_Alc == 1 &
      AV1_Dementia == 0 &
      AV1_Cind == 0 &
      !is.na(AV1_Alc_Total),
  ]
  data[complete.cases(data[, ..bl_covs])]
}
