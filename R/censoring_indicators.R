# Add absorbing indicators for censoring (LTFU)
add_cens_indicators <- function(
  data,
  max_follow_up,
  test_threshold_censoring = 1L,
  id_col = "shared_monash_id"
) {
  visits <- follow_up_visits(max_follow_up)
  data <- add_cog_availability(data, max_follow_up, test_threshold_censoring)

  for (k in visits) {
    prefix <- paste0("AV", k, "_")
    dementia_var <- paste0(prefix, "Dementia")
    death_var <- paste0(prefix, "Death")
    cog_future_var <- paste0(prefix, "CogAvailableOrLater")
    dementia_cens_var <- paste0(prefix, "Dementia_Cens")
    decline_cens_var <- paste0(prefix, "Decline_Cens")
    cind_cens_var <- paste0(prefix, "Cind_Cens")

    data[,
      (dementia_cens_var) := fcase(
        is.na(get(dementia_var)) & (is.na(get(death_var)) | get(death_var) == 0L),
        1L,
        default = 0L
      )
    ]

    data[,
      (decline_cens_var) := fcase(
        !get(cog_future_var) & (is.na(get(death_var)) | get(death_var) == 0L),
        1L,
        default = 0L
      )
    ]

    data[,
      (cind_cens_var) := fcase(
        get(dementia_cens_var) == 1L | get(decline_cens_var) == 1L,
        1L,
        default = pmax(get(decline_cens_var), get(dementia_cens_var))
      )
    ]
  }

  # Make censoring absorbing

  for (k in visits[visits > 1L]) {
    k_prev <- prev_visit(k)

    for (outcome in c("Dementia", "Decline", "Cind")) {
      cens_var <- paste0("AV", k, "_", outcome, "_Cens")
      cens_prev_var <- paste0("AV", k_prev, "_", outcome, "_Cens")

      data[,
        (cens_var) := fcase(
          get(cens_prev_var) == 1L,
          1L,
          default = get(cens_var)
        )
      ]
    }
  }

  data <- remove_cog_availability(data, max_follow_up)
  data <- add_death_censoring(data, max_follow_up)
  data
}

add_cog_availability <- function(data, max_follow_up, test_threshold_censoring) {
  cog_vars <- c("MMSE", "SDMT", "COWAT", "HVLT4")
  visits <- follow_up_visits(max_follow_up)

  for (k in visits) {
    cog_cols <- paste0("AV", k, "_", cog_vars)
    avail_var <- paste0("AV", k, "_CogAvailable")
    observed_var <- paste0("AV", k, "_CogObserved")
    after_death_var <- paste0("AV", k, "_CogAfterDeath")
    visit_dsr <- paste0("AV", k, "_DSR")
    death_var <- paste0("AV", k, "_Death")
    data[, (avail_var) := rowSums(!is.na(.SD)) >= test_threshold_censoring, .SDcols = cog_cols]
    data[, (observed_var) := rowSums(!is.na(.SD)) > 0L, .SDcols = cog_cols]

    # Preserve structural missingness before MICE fills cognitive scores. Visit dates
    # distinguish assessments before/after death within an annual interval. Without
    # dates, use the annual death indicator and original test availability. On the
    # death date, preserve observed testing but do not invent an unobserved assessment.
    data[,
      (after_death_var) := fcoalesce(Death == 1L, FALSE) &
        fcase(
          !is.na(Death_DSR) & !is.na(get(visit_dsr)),
          Death_DSR < get(visit_dsr) |
            (Death_DSR == get(visit_dsr) & !get(observed_var)),
          default = fcoalesce(get(death_var) == 1L, FALSE) & !get(observed_var)
        )
    ]
    if (k > 1L) {
      prev_after_death_var <- paste0("AV", prev_visit(k), "_CogAfterDeath")
      data[, (after_death_var) := get(prev_after_death_var) | get(after_death_var)]
    }
  }

  future_var_next <- NULL
  for (k in rev(visits)) {
    avail_var <- paste0("AV", k, "_CogAvailable")
    future_var <- paste0("AV", k, "_CogAvailableOrLater")
    if (is.null(future_var_next)) {
      data[, (future_var) := get(avail_var)]
    } else {
      data[, (future_var) := get(avail_var) | get(future_var_next)]
    }
    future_var_next <- future_var
  }

  data
}

remove_cog_availability <- function(data, max_follow_up) {
  visits <- follow_up_visits(max_follow_up)
  flag_vars <- c(
    paste0("AV", visits, "_CogAvailable"),
    paste0("AV", visits, "_CogAvailableOrLater")
  )
  data[, (intersect(flag_vars, names(data))) := NULL]
  data
}

# Add censoring for death outcome
add_death_censoring <- function(data, max_follow_up) {
  for (k in follow_up_visits(max_follow_up)) {
    var_cens <- paste0("AV", k, "_Death_Cens")
    var_death <- paste0("AV", k, "_Death")

    # Censoring: lost to follow-up (no death observed and no death occurred)
    data[,
      (var_cens) := fcase(
        is.na(get(var_death)),
        1L,
        default = 0L
      )
    ]
  }

  # Censoring is absorbing
  for (k in follow_up_visits(max_follow_up)[-1]) {
    k_prev <- prev_visit(k)
    var_cens <- paste0("AV", k, "_Death_Cens")
    var_cens_prev <- paste0("AV", k_prev, "_Death_Cens")
    var_death_prev <- paste0("AV", k_prev, "_Death")

    data[,
      (var_cens) := fcase(
        get(var_cens_prev) == 1L,
        1L,
        get(var_death_prev) == 1L,
        0L,
        default = get(var_cens)
      )
    ]
  }

  data
}
