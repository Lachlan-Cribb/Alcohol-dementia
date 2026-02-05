# ==============================================================================
# Dependency structure for data generation
# ==============================================================================

dependencies <- list(
  # ----- Time-varying covariates -----
  # Each L depends on: baseline W, own lags (t-1, t-2, t-3), prior L's at t

  L1 = c(
    "t",
    "W1",
    "L1.{t-1}",
    "L2.{t-1}",
    "L3.{t-1}",
    "A.{t-1}"
  ),

  L2 = c(
    "t",
    "W1",
    "W2",
    "L3.{t-1}",
    "L5.{t-1}",
    "A.{t-1}",
    "L5.{t-2}"
  ),

  L3 = c(
    "W1",
    "W2",
    "L1.{t}",
    "L2.{t}"
  ),

  L4 = c(
    "t",
    "L2.{t-1}"
  ),

  L5 = c(
    "t",
    "W1",
    "W2",
    "L2.{t}",
    "L5.{t-1}",
    "L5.{t-2}"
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
    "L2.{t-1}",
    "L5.{t-1}",
    "A.{t-1}",
    "A.{t-2}",
    "L2.{t-3}",
    "A.{t-3}"
  ),

  # ----- Events -----
  # Events depend on: baseline W, all L at t, A at t and lags

  C = c(
    "t",
    "L2.{t}",
    "L1.{t-1}",
    "L2.{t-1}",
    "L5.{t-1}"
  ),

  D = c(
    "t",
    "W1",
    "W2",
    "L2.{t}",
    "L3.{t}",
    "L4.{t}",
    "A.{t}"
  ),

  Y = c(
    "t",
    "W1",
    "W2",
    "L1.{t}",
    "L2.{t}",
    "L3.{t}",
    "L4.{t}",
    "L5.{t}",
    "A.{t}",
    "L1.{t-1}",
    "A.{t-1}",
    "A.{t-2}",
    "L5.{t-3}"
  )
)

# ==============================================================================
# Coefficient definitions
# ==============================================================================

coefs <- list(
  # L1: normal
  L1 = c(0.1, -0.05, -0.1, 0.2, -0.05, -0.2, -0.05),

  # L2: normal
  L2 = c(-0.3, -0.1, -0.15, 0.15, -0.5, 0.1, -0.15, 0.05),

  # L3: binary
  L3 = c(-2.5, -0.05, -0.5, -0.1, -0.4),

  # L4: binary
  L4 = c(-3.5, 0.15, 0.05),

  # L5: normal
  L5 = c(-0.4, -0.1, -0.1, 0.1, 0.3, 0.1, 0.05),

  # A: binary
  A = c(-0.6, 0.05, 0.1, -0.2, 0.025, -0.05, 0.5, 0.15, -0.02, -0.05, -0.02, -0.02, 1, -0.05, 0.6),

  # C: censoring
  C = c(-3.25, 0.3, -0.1, -0.02, -0.02, -0.02),

  # D: competing event
  D = c(-2.75, -0.3, 0.3, -0.4, -0.25, 0.4, 0.6, -0.15),

  # Y: event
  Y = c(-3.5, 0.2, 0.2, 0.35, -0.2, -0.5, -0.2, 0.1, -0.5, -0.1, -0.02, -0.1, -0.05, -0.05)
)

# ==============================================================================
# select_history: Build design matrix from parents
# ==============================================================================

select_history <- function(data, var, time, dependencies) {
  deps <- dependencies[[var]]
  n <- nrow(data)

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

sim_data <- function(n, times, dependencies, coefs, intervention = "natural", seed = NULL) {
  if (!is.null(seed)) {
    set.seed(seed)
  }
  # Initialize with baseline covariates
  data <- data.table(
    id = 1:n,
    W1 = rnorm(n),
    W2 = rbinom(n, 1, plogis(0)),
    W3 = rnorm(n)
  )

  for (time in seq_len(times)) {
    data$t <- time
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
    if (time == 1) {
      absorbed <- rep(FALSE, n)
      prev_L3 <- rep(0L, n)
      prev_L4 <- rep(0L, n)
      prev_C <- rep(0L, n)
      prev_D <- rep(0L, n)
      prev_Y <- rep(0L, n)
    } else {
      prev_L3 <- data[[paste0("L2.", time - 1)]]
      prev_L4 <- data[[paste0("L3.", time - 1)]]
      prev_C <- data[[paste0("C.", time - 1)]]
      prev_D <- data[[paste0("D.", time - 1)]]
      prev_Y <- data[[paste0("Y.", time - 1)]]
      absorbed <- prev_C == 1 | prev_D == 1 | prev_Y == 1
    }

    # Generate L variables (continuous: L1, L2, L5; binary absorbing: L2, L3)
    data[[L1]] <- ifelse(
      absorbed,
      NA_real_,
      as.vector(select_history(data, "L1", time, dependencies) %*% coefs[["L1"]]) +
        rnorm(n, 0, 0.5)
    )

    data[[L2]] <- ifelse(
      absorbed,
      NA_real_,
      as.vector(select_history(data, "L2", time, dependencies) %*% coefs[["L2"]]) +
        rnorm(n, 0, 0.5)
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

    data[[L4]] <- fcase(
      absorbed,
      NA_integer_,
      prev_L4 == 1,
      1L,
      default = rbinom(
        n,
        1,
        plogis(as.vector(select_history(data, "L4", time, dependencies) %*% coefs[["L4"]]))
      )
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

    # Generate censoring if intervention == "natural"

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
            as.vector(select_history(data, "C", time, dependencies) %*% coefs[["C"]])
          )
        )
      )
    } else {
      data[[C]] <- fifelse(absorbed, NA_integer_, 0L)
    }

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
          as.vector(select_history(data, "D", time, dependencies) %*% coefs[["D"]])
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
        plogis(as.vector(select_history(data, "Y", time, dependencies) %*% coefs[["Y"]]))
      )
    )

    if (intervention == "natural") {
      data[[Y]] <- fifelse(data[[C]] == 1 & !is.na(data[[C]]), NA_integer_, data[[Y]])
      data[[D]] <- fifelse(data[[C]] == 1 & !is.na(data[[C]]), NA_integer_, data[[D]])
    }
  }

  # Set '.' time index to '_'
  setnames(data, names(data), gsub("\\.", "_", names(data)))
  data
}
