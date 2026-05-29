# Compute total weekly alcohol intake
total_weekly_alcohol <- function(data, final_exposure_time) {
  data <- copy(data)
  for (k in c("BL", paste0("AV", 1:final_exposure_time))) {
    new_quantity_var <- paste0(k, "_Alc_Quantity")
    old_quantity_var <- paste0(k, "_AlcNo")
    new_freq_var <- paste0(k, "_Alc_Freq")
    old_freq_var <- paste0(k, "_AlcDays")
    total_var <- paste0(k, "_Alc_Total")
    alc_21 <- paste0(k, "_Alc_21")

    # Quantity per standard drinking day
    data[,
      (new_quantity_var) := {
        x <- get(old_quantity_var)
        fcase(
          x == 0,
          0,
          x == 1,
          1.5,
          x == 2,
          3.5,
          x == 3,
          6.5,
          x == 4,
          10.5,
          x == 5,
          16.5,
          x == 6,
          24
        )
      }
    ]

    # Frequency of drinking per week
    data[,
      (new_freq_var) := {
        x <- get(old_freq_var)
        fcase(
          x == 0,
          0,
          x == 1,
          0.5,
          x == 2,
          1.5,
          x == 3,
          3.5,
          x == 4,
          5.5,
          x == 5,
          7
        )
      }
    ]

    data[, (total_var) := get(new_quantity_var) * get(new_freq_var)]

    # Convert US standard drinks (14 g) to Australian standard drinks (10 g).
    data[Country == 2, (total_var) := get(total_var) * (14 / 10)]

    # Alcohol intake <= 168 grams per week (Lancet Commission threshold)
    # Equivalent to 21 UK standard drinks or 16.8 Australian standards
    data[, (alc_21) := fifelse(get(total_var) <= 16.8, 1, 0)]
  }

  data
}
