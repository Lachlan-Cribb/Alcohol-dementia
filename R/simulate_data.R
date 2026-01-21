sim_data <- function(n, max_time = 8, seed = NULL) {
  if (!is.null(seed)) {
    set.seed(seed)
  }

  records <- vector("list", n)

  for (i in seq_len(n)) {
    # Baseline covariate L0
    L0_i <- runif(1)

    # Initialize time-varying variables
    L1_prev <- 0
    L2_prev <- 0
    A_prev <- 0
    A_cumsum <- 0

    person_data <- vector("list", max_time)

    for (t in seq_len(max_time)) {
      # Time-varying covariate L1 (Gaussian)
      # Depends on: L0, previous L1, previous treatment
      L1_t <- 0.25 * L0_i + 0.7 * L1_prev - 0.1 * A_prev + rnorm(1)

      # Time-varying covariate L2 (binary)
      # Depends on: L0, previous L2, previous treatment, current L1
      prob_L2 <- plogis(-0.25 + 0.8 * L2_prev - 0.075 * A_prev - 0.15 * L0_i - 0.1 * L1_t)
      L2_t <- rbinom(1, 1, prob_L2)

      # Treatment A (binary, time-varying)
      # Depends on: L0, current L1, current L2, previous treatment
      prob_A <- plogis(-0.15 + 0.3 * L0_i - 0.25 * L1_t + 0.2 * L2_t + 0.5 * A_prev)
      A_t <- rbinom(1, 1, prob_A)
      A_cumsum <- A_cumsum + A_t

      # Temporal sequence: C -> D -> Y
      # Censoring C (absorbing state, checked first)
      # Depends on: L0, L1, L2, treatment, time
      prob_C <- plogis(
        -3.5 + 0.2 * L0_i + 0.1 * L1_t - 0.15 * L2_t - 0.2 * A_t + 0.25 * t
      )
      C_t <- rbinom(1, 1, prob_C)

      # Competing event D (absorbing state, only if C = 0)
      if (C_t == 0) {
        prob_D <- plogis(
          -4 -
            0.1 * A_t -
            0.1 * A_cumsum +
            0.3 * L0_i +
            0.15 * L1_t +
            0.2 * L2_t +
            0.03 * t +
            0.015 * t * t
        )
        D_t <- rbinom(1, 1, prob_D)
      } else {
        D_t <- NA
      }

      # Outcome Y (absorbing state, only if C = 0 and D = 0)
      if (C_t == 0 && D_t == 0) {
        prob_Y <- plogis(
          -3.25 -
            0.3 * A_t -
            0.2 * A_cumsum +
            0.6 * L0_i +
            0.25 * L1_t +
            0.4 * L2_t +
            0.05 * t +
            0.01 * t * t
        )
        Y_t <- rbinom(1, 1, prob_Y)
      } else {
        Y_t <- NA
      }

      person_data[[t]] <- data.table(
        id = i,
        time = t,
        L0 = L0_i,
        L1 = L1_t,
        L2 = L2_t,
        A = A_t,
        C = C_t,
        D = D_t,
        Y = Y_t
      )

      # Stop if C, D, or Y occurred
      if (C_t == 1 || D_t == 1 || Y_t == 1) {
        break
      }

      # Update lagged values
      L1_prev <- L1_t
      L2_prev <- L2_t
      A_prev <- A_t
    }

    records[[i]] <- rbindlist(person_data)
  }

  long <- rbindlist(records)

  # Convert to wide format
  time_varying <- c("L1", "L2", "A", "C", "D", "Y")
  wide <- dcast(
    long,
    id + L0 ~ time,
    value.var = time_varying,
    sep = "_"
  )

  # Rename columns from Y_t to AVt_Y format
  old_names <- setdiff(names(wide), c("id", "time", "L0"))
  old_names_no_suffix <- gsub("_.*", "", old_names)
  old_names_suffix <- gsub(".*_", "", old_names)
  new_prefix <- paste0("AV", old_names_suffix, "_")
  new_names <- paste0(new_prefix, old_names_no_suffix)
  setnames(wide, old_names, new_names)

  # LOCF for absorbing variables
  wide <- event_locf(wide, paste0("AV", seq_len(max_time), "_C"))
  wide <- event_locf(wide, paste0("AV", seq_len(max_time), "_D"))
  wide <- event_locf(wide, paste0("AV", seq_len(max_time), "_Y"))

  # Reorder columns: id, L0, then time-ordered variables
  time_cols <- unlist(lapply(seq_len(max_time), function(t) {
    paste0("AV", t, "_", time_varying)
  }))
  time_cols <- intersect(time_cols, names(wide))
  setcolorder(wide, c("id", "L0", time_cols))

  wide
}
