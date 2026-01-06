# For intermittently missing covariates, use last observation carried forward
locf_intermittent <- function(data, covariates, id_var = "shared_monash_id") {
  data <- copy(data)

  for (var in covariates) {
    # get column names for this covariate
    cols <- grep(paste0("_", var, "$"), names(data), value = TRUE)
    cols <- cols[order(as.numeric(gsub("\\D", "", cols)))]

    if (length(cols) == 0) {
      next
    }

    # stack covariate in long format
    long <- melt(
      data[, .SD, .SDcols = c(id_var, cols)],
      measure.vars = cols,
      id.vars = id_var,
      variable.name = "visit",
      value.name = "value"
    )

    # extract visit number for ordering
    long[, visit_num := as.numeric(gsub("\\D", "", visit))]
    setorderv(long, c(id_var, "visit_num"))

    # for each participant, check if any future non-missing values exist
    long[,
      has_future_obs := {
        last_obs <- max(which(!is.na(value)), na.rm = TRUE)
        if (is.infinite(last_obs)) FALSE else .I <= last_obs
      },
      by = id_var
    ]

    # apply LOCF only where future observations exist
    long[
      has_future_obs == TRUE,
      value := nafill(value, type = "locf"),
      by = id_var
    ]

    # reshape back to wide
    wide <- dcast(long, get(id_var) ~ visit, value.var = "value")
    setnames(wide, "id_var", id_var)

    # update original data
    data[wide, (cols) := mget(cols), on = id_var]
  }

  data
}
