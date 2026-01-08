# Compute total weekly alcohol intake
total_weekly_alcohol <- function(
  data,
  final_exposure_time = 6
) {
  for (i in c("BL", paste0("AV", 1:final_exposure_time))) {
    new_quantity_var <- paste0(i, "_Alc_Quantity")
    old_quantity_var <- paste0(i, "_AlcNo")
    new_freq_var <- paste0(i, "_Alc_Freq")
    old_freq_var <- paste0(i, "_AlcDays")
    total_var <- paste0(i, "_Alc_Total")
    alc_binary <- paste0(i, "_Alc_Binary")

    # Quantity per standard drinking day
    data[[new_quantity_var]] <- fcase(
      data[[old_quantity_var]] == 1,
      1.5,
      data[[old_quantity_var]] == 2,
      3.5,
      data[[old_quantity_var]] == 3,
      6.5,
      data[[old_quantity_var]] == 4,
      10.5,
      data[[old_quantity_var]] == 5,
      16.5,
      data[[old_quantity_var]] == 6,
      24
    )

    # Frequency of drinking per week
    data[[new_freq_var]] <- fcase(
      data[[old_freq_var]] == 1,
      0.5,
      data[[old_freq_var]] == 2,
      1.5,
      data[[old_freq_var]] == 3,
      3.5,
      data[[old_freq_var]] == 4,
      5.5,
      data[[old_freq_var]] == 5,
      7
    )

    data[[total_var]] <- data[[new_quantity_var]] * data[[new_freq_var]]
    data[[alc_21]] <- ifelse(data[[total_var]] <= 21, 1, 0)
    data[[alc_14]] <- ifelse(data[[total_var]] <= 14, 1, 0)
  }

  data
}
