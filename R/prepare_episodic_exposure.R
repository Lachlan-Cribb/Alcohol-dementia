add_episodic_exposure <- function(data, final_exposure_time) {
  data <- copy(data)
  grams_per_drink <- fifelse(data$Country == 2, 14, 10)

  for (visit in c("BL", paste0("AV", seq_len(final_exposure_time)))) {
    alc_21 <- paste0(visit, "_Alc_21")
    quantity <- paste0(visit, "_Alc_Quantity")
    episodic <- paste0(visit, "_Alc_episodic")

    data[, (episodic) := as.integer(get(alc_21) == 1 & get(quantity) * grams_per_drink < 40)]
  }

  data[]
}
