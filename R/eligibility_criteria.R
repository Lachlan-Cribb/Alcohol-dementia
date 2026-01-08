apply_eligibility <- function(data) {
  data[BL_Alc_Total >= 21 & BL_Alc == 1 & AV1_Dementia == 0 & AV1_Cind == 0, ]
}
