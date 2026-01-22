sim_data <- function(n, max_time = 8, seed = NULL) {
  if (!is.null(seed)) {
    set.seed(seed)
  }

  # Baseline covariate L0 for all individuals
  L0 <- runif(n)

  # Initialize storage matrices (n x max_time)
  L1_mat <- matrix(NA_real_, n, max_time)
  L2_mat <- matrix(NA_integer_, n, max_time)
  A_mat <- matrix(NA_integer_, n, max_time)
  C_mat <- matrix(NA_integer_, n, max_time)
  D_mat <- matrix(NA_integer_, n, max_time)
  Y_mat <- matrix(NA_integer_, n, max_time)

  # Track who is still at risk (not censored/competing/outcome)
  at_risk <- rep(TRUE, n)

  # Initialize lagged values
  L1_prev <- rep(0, n)
  L2_prev <- rep(0, n)
  A_prev <- rep(0, n)
  A_cumsum <- rep(0, n)

  for (t in seq_len(max_time)) {
    idx <- which(at_risk)
    n_risk <- length(idx)
    if (n_risk == 0) {
      break
    }

    # L1 (Gaussian)
    L1_t <- 0.25 * L0[idx] + 0.7 * L1_prev[idx] - 0.1 * A_prev[idx] + rnorm(n_risk)
    L1_mat[idx, t] <- L1_t

    # L2 (binary)
    prob_L2 <- plogis(
      -0.25 + 0.8 * L2_prev[idx] - 0.075 * A_prev[idx] - 0.15 * L0[idx] - 0.1 * L1_t
    )
    L2_t <- rbinom(n_risk, 1, prob_L2)
    L2_mat[idx, t] <- L2_t

    # Treatment A
    prob_A <- plogis(-0.15 + 0.3 * L0[idx] - 0.25 * L1_t + 0.2 * L2_t + 0.5 * A_prev[idx])
    A_t <- rbinom(n_risk, 1, prob_A)
    A_mat[idx, t] <- A_t
    A_cumsum[idx] <- A_cumsum[idx] + A_t

    # Censoring C
    prob_C <- plogis(-3.5 + 0.2 * L0[idx] + 0.1 * L1_t - 0.15 * L2_t - 0.2 * A_t + 0.25 * t)
    C_t <- rbinom(n_risk, 1, prob_C)
    C_mat[idx, t] <- C_t

    # Competing event D (only if C == 0)
    uncens <- C_t == 0
    idx_uncens <- idx[uncens]
    if (length(idx_uncens) > 0) {
      prob_D <- plogis(
        -4 -
          0.1 * A_t[uncens] -
          0.1 * A_cumsum[idx_uncens] +
          0.3 * L0[idx_uncens] +
          0.15 * L1_t[uncens] +
          0.2 * L2_t[uncens] +
          0.03 * t +
          0.015 * t * t
      )
      D_t <- rbinom(length(idx_uncens), 1, prob_D)
      D_mat[idx_uncens, t] <- D_t

      # Outcome Y (only if C == 0 and D == 0)
      no_compete <- D_t == 0
      idx_no_compete <- idx_uncens[no_compete]
      if (length(idx_no_compete) > 0) {
        prob_Y <- plogis(
          -3.25 -
            0.3 * A_t[uncens][no_compete] -
            0.2 * A_cumsum[idx_no_compete] +
            0.6 * L0[idx_no_compete] +
            0.25 * L1_t[uncens][no_compete] +
            0.4 * L2_t[uncens][no_compete] +
            0.05 * t +
            0.01 * t * t
        )
        Y_t <- rbinom(length(idx_no_compete), 1, prob_Y)
        Y_mat[idx_no_compete, t] <- Y_t
      }
    }

    # Update at_risk: remove those with C=1, D=1, or Y=1
    absorbed <- C_mat[idx, t] == 1 |
      (!is.na(D_mat[idx, t]) & D_mat[idx, t] == 1) |
      (!is.na(Y_mat[idx, t]) & Y_mat[idx, t] == 1)
    at_risk[idx[absorbed]] <- FALSE

    # Update lagged values for those still at risk
    still_at_risk <- idx[!absorbed]
    L1_prev[still_at_risk] <- L1_mat[still_at_risk, t]
    L2_prev[still_at_risk] <- L2_mat[still_at_risk, t]
    A_prev[still_at_risk] <- A_mat[still_at_risk, t]
  }

  # Build long data.table
  long <- data.table(
    id = rep(seq_len(n), each = max_time),
    time = rep(seq_len(max_time), n),
    L0 = rep(L0, each = max_time),
    L1 = as.vector(t(L1_mat)),
    L2 = as.vector(t(L2_mat)),
    A = as.vector(t(A_mat)),
    C = as.vector(t(C_mat)),
    D = as.vector(t(D_mat)),
    Y = as.vector(t(Y_mat))
  )

  # Remove NA rows (after absorbing event)
  long <- long[!is.na(C)]

  # Convert to wide format (same as original)
  time_varying <- c("L1", "L2", "A", "C", "D", "Y")
  wide <- dcast(long, id + L0 ~ time, value.var = time_varying, sep = "_")

  old_names <- setdiff(names(wide), c("id", "time", "L0"))
  old_names_no_suffix <- gsub("_.*", "", old_names)
  old_names_suffix <- gsub(".*_", "", old_names)
  new_prefix <- paste0("AV", old_names_suffix, "_")
  new_names <- paste0(new_prefix, old_names_no_suffix)
  setnames(wide, old_names, new_names)

  wide <- event_locf(wide, paste0("AV", seq_len(max_time), "_C"))
  wide <- event_locf(wide, paste0("AV", seq_len(max_time), "_D"))
  wide <- event_locf(wide, paste0("AV", seq_len(max_time), "_Y"))

  time_cols <- unlist(lapply(seq_len(max_time), function(t) {
    paste0("AV", t, "_", time_varying)
  }))
  time_cols <- intersect(time_cols, names(wide))
  setcolorder(wide, c("id", "L0", time_cols))

  wide
}
