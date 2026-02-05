# ==============================================================================
# Dependency structure for data generation
# ==============================================================================

dependencies <- list(
  # ----- Time-varying covariates -----
  # Each L depends on: baseline W, own lags (t-1, t-2, t-3), prior L's at t

  L1 = c(
    "W1",
    "W2",
    "W3",
    "L1.{t-1}",
    "L1.{t-2}",
    "L1.{t-3}",
    "L2.{t-1}",
    "L3.{t-1}",
    "A.{t-1}",
    "A.{t-2}"
  ),

  L2 = c(
    "W1",
    "W2",
    "W3",
    "L1.{t}",
    "L1.{t-1}",
    "L4.{t-1}",
    "L5.{t-1}",
    "A.{t-1}",
    "A.{t-2}"
  ),

  L3 = c(
    "W1",
    "W2",
    "W3",
    "L1.{t}",
    "L2.{t}",
    "L1.{t-1}",
    "L4.{t-1}",
    "L5.{t-1}",
    "A.{t-1}",
    "A.{t-2}"
  ),

  L4 = c(
    "W1",
    "W2",
    "W3",
    "L1.{t}",
    "L2.{t}",
    "L3.{t}",
    "L4.{t-1}",
    "L4.{t-2}",
    "L4.{t-3}",
    "L1.{t-1}",
    "L2.{t-1}",
    "L5.{t-1}",
    "A.{t-1}",
    "A.{t-2}"
  ),

  L5 = c(
    "W1",
    "W2",
    "W3",
    "L1.{t}",
    "L2.{t}",
    "L3.{t}",
    "L4.{t}",
    "L5.{t-1}",
    "L5.{t-2}",
    "L5.{t-3}",
    "L1.{t-1}",
    "L4.{t-1}",
    "A.{t-1}",
    "A.{t-2}"
  ),

  # ----- Treatment -----
  # A depends on: baseline W, all L at t, L1 lags, A lags
  A = c(
    "W1",
    "W2",
    "W3",
    "L1.{t}",
    "L2.{t}",
    "L3.{t}",
    "L4.{t}",
    "L5.{t}",
    "L1.{t-1}",
    "L1.{t-2}",
    "L1.{t-3}",
    "L4.{t-1}",
    "L4.{t-2}",
    "L4.{t-3}",
    "A.{t-1}",
    "A.{t-2}",
    "A.{t-3}"
  ),

  # ----- Events -----
  # Events depend on: baseline W, all L at t, A at t and lags

  C = c(
    "W1",
    "W2",
    "W3",
    "L1.{t}",
    "L2.{t}",
    "L3.{t}",
    "L4.{t}",
    "L5.{t}",
    "L1.{t-1}",
    "L1.{t-2}",
    "L1.{t-3}",
    "A.{t}",
    "A.{t-1}",
    "A.{t-2}",
    "A.{t-3}"
  ),

  D = c(
    "W1",
    "W2",
    "W3",
    "L1.{t}",
    "L2.{t}",
    "L3.{t}",
    "L4.{t}",
    "L5.{t}",
    "L1.{t-1}",
    "L1.{t-2}",
    "L1.{t-3}",
    "L4.{t-1}",
    "L4.{t-2}",
    "A.{t}",
    "A.{t-1}",
    "A.{t-2}",
    "A.{t-3}"
  ),

  Y = c(
    "W1",
    "W2",
    "W3",
    "L1.{t}",
    "L2.{t}",
    "L3.{t}",
    "L4.{t}",
    "L5.{t}",
    "L1.{t-1}",
    "L1.{t-2}",
    "L1.{t-3}",
    "L5.{t-1}",
    "L5.{t-2}",
    "A.{t}",
    "A.{t-1}",
    "A.{t-2}",
    "A.{t-3}"
  )
)

# ==============================================================================
# Coefficient definitions
# ==============================================================================

coefs <- list(
  # L1: normal
  L1 = c(0.1, 0.2, -0.3, 0.1, 0.5, 0.3, 0.15, 0.1, 0.1, -0.075, -0.03),

  # L2: binary
  L2 = c(-3, 0.1, 0.4, -0.1, 0.15, 0.1, 0.1, 0.1, -0.1, -0.05),

  # L3: binary
  L3 = c(-3, -0.1, 0.2, 0.15, 0.1, 0.15, 0.1, 0.1, 0.1, -0.1, -0.05),

  # L4: normal
  L4 = c(0.0, 0.15, -0.2, 0.1, 0.1, 0.1, 0.1, 0.5, 0.3, 0.15, 0.1, 0.1, 0.1, -0.1, -0.05),

  # L5: normal
  L5 = c(0.2, -0.1, 0.1, 0.2, 0.1, 0.1, 0.1, 0.1, 0.5, 0.3, 0.15, 0.1, 0.1, -0.1, -0.05),

  # A: binary
  A = c(
    -1.0,
    0.1,
    0.2,
    -0.1,
    0.3,
    0.15,
    0.1,
    0.1,
    0.05,
    0.2,
    0.1,
    0.05,
    0.15,
    0.1,
    0.05,
    0.35,
    0.2,
    0.1
  ),

  # C: censoring
  C = c(
    -3.25,
    0.1,
    0.2,
    -0.1,
    0.1,
    0.1,
    0.1,
    0.05,
    -0.1,
    0.15,
    0.1,
    0.05,
    -0.05,
    -0.1,
    -0.05,
    -0.02
  ),

  # D: competing event
  D = c(
    -5.0,
    0.2,
    0.3,
    0.1,
    0.2,
    0.1,
    0.15,
    0.1,
    0.05,
    0.15,
    0.1,
    0.05,
    0.1,
    0.05,
    -0.15,
    -0.06,
    -0.06,
    -0.015
  ),

  # Y: event
  Y = c(
    -4.0,
    0.15,
    0.25,
    0.1,
    0.2,
    0.15,
    0.1,
    0.1,
    0.05,
    0.15,
    0.1,
    0.05,
    0.1,
    0.05,
    -0.4,
    -0.25,
    -0.15,
    -0.12
  ),

  # Time-varying intercept for events (C, D, Y)
  time_linear = 0.15,
  time_quad = 0.025
)

# ==============================================================================
# select_history: Build design matrix from parents
# ==============================================================================
select_history <- function(data, var, time, dependencies) {
  deps <- dependencies[[var]]
  n <- nrow(data)

  # Resolve each dependency template

  values <- lapply(deps, function(dep) {
    if (grepl("\\{t\\}", dep)) {
      # Current time reference: e.g., L1.{t} -> L1.0
      col_name <- gsub("\\{t\\}", paste0(".", time), dep)
      if (col_name %in% names(data)) {
        val <- data[[col_name]]
        val[is.na(val)] <- 0
        val
      } else {
        rep(0, n)
      }
    } else if (grepl("\\{t-([0-9]+)\\}", dep)) {
      # Lagged reference: e.g., L1.{t-1} -> L1.-1 (invalid) or L1.0
      lag <- as.integer(sub(".*\\{t-([0-9]+)\\}.*", "\\1", dep))
      lag_time <- time - lag
      if (lag_time < 0) {
        rep(0, n)
      } else {
        col_name <- gsub("\\{t-[0-9]+\\}", paste0(".", lag_time), dep)
        if (col_name %in% names(data)) {
          val <- data[[col_name]]
          val[is.na(val)] <- 0
          val
        } else {
          rep(0, n)
        }
      }
    } else {
      # Baseline variable (no time index): e.g., W1, W2, W3
      if (dep %in% names(data)) {
        data[[dep]]
      } else {
        rep(0, n)
      }
    }
  })

  # Combine into matrix with intercept
  design_matrix <- do.call(cbind, values)
  cbind(1, design_matrix)
}

# ==============================================================================
# sim_data: Generate longitudinal data with time-varying confounding
# ==============================================================================

sim_data <- function(n, times, dependencies, coefs, intervention = "natural", seed = 1234) {
  set.seed(seed)
  # Initialize with baseline covariates
  data <- data.table(
    id = 1:n,
    W1 = rnorm(n),
    W2 = rbinom(n, 1, plogis(-1)),
    W3 = rnorm(n)
  )

  for (time in 0:(times - 1)) {
    # Variable names for this time point
    L1 <- paste0("L1.", time)
    L2 <- paste0("L2.", time)
    L3 <- paste0("L3.", time)
    L4 <- paste0("L4.", time)
    L5 <- paste0("L5.", time)
    A <- paste0("A.", time)
    C <- paste0("C.", time)
    D <- paste0("D.", time)
    Y <- paste0("Y.", time)

    # Get previous time values (or defaults for time 0)
    if (time == 0) {
      absorbed <- rep(FALSE, n)
      prev_L2 <- rep(0L, n)
      prev_L3 <- rep(0L, n)
      prev_C <- rep(0L, n)
      prev_D <- rep(0L, n)
      prev_Y <- rep(0L, n)
    } else {
      prev_L2 <- data[[paste0("L2.", time - 1)]]
      prev_L3 <- data[[paste0("L3.", time - 1)]]
      prev_C <- data[[paste0("C.", time - 1)]]
      prev_D <- data[[paste0("D.", time - 1)]]
      prev_Y <- data[[paste0("Y.", time - 1)]]
      absorbed <- prev_C == 1 | prev_D == 1 | prev_Y == 1
    }

    # Generate L variables (continuous: L1, L4, L5; binary absorbing: L2, L3)
    data[[L1]] <- ifelse(
      absorbed,
      NA_real_,
      as.vector(select_history(data, "L1", time, dependencies) %*% coefs[["L1"]]) +
        rnorm(n, 0, 0.5)
    )

    data[[L2]] <- fcase(
      absorbed,
      NA_integer_,
      prev_L2 == 1,
      1L,
      default = rbinom(
        n,
        1,
        plogis(as.vector(select_history(data, "L2", time, dependencies) %*% coefs[["L2"]]))
      )
    )

    data[[L3]] <- fcase(
      absorbed,
      NA_integer_,
      prev_L3 == 1,
      1L,
      default = rbinom(
        n,
        1,
        plogis(as.vector(select_history(data, "L3", time, dependencies) %*% coefs[["L3"]]))
      )
    )

    data[[L4]] <- ifelse(
      absorbed,
      NA_real_,
      as.vector(select_history(data, "L4", time, dependencies) %*% coefs[["L4"]]) +
        rnorm(n, 0, 0.5)
    )

    data[[L5]] <- ifelse(
      absorbed,
      NA_real_,
      as.vector(select_history(data, "L5", time, dependencies) %*% coefs[["L5"]]) +
        rnorm(n, 0, 0.5)
    )

    # Generate treatment A (binary)
    if (intervention == "always_treat") {
      data[[A]] <- ifelse(absorbed, NA_integer_, 1L)
    } else {
      # Natural course: draw from treatment model
      data[[A]] <- ifelse(
        absorbed,
        NA_integer_,
        rbinom(
          n,
          1,
          plogis(as.vector(select_history(data, "A", time, dependencies) %*% coefs[["A"]]))
        )
      )
    }

    # Generate events (C, D, Y) with time-varying baseline hazard
    time_haz <- coefs[["time_linear"]] * time + coefs[["time_quad"]] * time^2

    data[[D]] <- fcase(
      is.na(prev_D),
      NA_integer_,
      prev_D == 1,
      1L,
      prev_Y == 1,
      NA_integer_,
      default = rbinom(
        n,
        1,
        plogis(
          as.vector(select_history(data, "D", time, dependencies) %*% coefs[["D"]]) + time_haz
        )
      )
    )

    data[[Y]] <- fcase(
      is.na(prev_Y),
      NA_integer_,
      prev_Y == 1,
      1L,
      data[[D]] == 1,
      0L,
      default = rbinom(
        n,
        1,
        plogis(
          as.vector(select_history(data, "Y", time, dependencies) %*% coefs[["Y"]]) + time_haz
        )
      )
    )

    ## Add censoring if intervention == "natural"

    if (intervention == "natural") {
      data[[C]] <- fcase(
        is.na(prev_C),
        NA_integer_,
        prev_C == 1,
        1L,
        prev_D == 1 | prev_Y == 1,
        NA_integer_,
        default = rbinom(
          n,
          1,
          plogis(
            as.vector(select_history(data, "C", time, dependencies) %*% coefs[["C"]]) + time_haz
          )
        )
      )
      data[[Y]] <- fifelse(data[[C]] == 1 & !is.na(data[[C]]), NA_integer_, data[[Y]])
      data[[D]] <- fifelse(data[[C]] == 1 & !is.na(data[[C]]), NA_integer_, data[[D]])
    } else {
      data[[C]] <- rep(0L, n)
    }
  }

  data
}
