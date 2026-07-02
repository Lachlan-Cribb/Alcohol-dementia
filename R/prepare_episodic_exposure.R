add_episodic_exposure <- function(data, final_exposure_time) {
  data <- copy(data)

  for (visit in c("BL", paste0("AV", seq_len(final_exposure_time)))) {
    alc_21 <- paste0(visit, "_Alc_21")
    alc_no <- paste0(visit, "_AlcNo")
    episodic <- paste0(visit, "_Alc_episodic")

    data[, (episodic) := as.integer(get(alc_21) == 1 & get(alc_no) < 3)]
  }

  data[]
}
