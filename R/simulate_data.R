# ==============================================================================
# sim_data: Generate longitudinal data with time-varying confounding
# ==============================================================================

sim_data <- function(n, max_time = 8, seed = 1234, true_risk = FALSE) {
  D <- DAG.empty()
  D <-
    D +
    ## Baseline
    node("W1", distr = "rnorm") +
    node("W2", distr = "rbern", prob = 0.5) +
    node("W3", distr = "rnorm") +
    node("L1", t = 1, distr = "rnorm", mean = 0.1 + -0.05 * t + -0.1 * W1, sd = 1) +
    node("L2", t = 1, distr = "rnorm", mean = -0.3 + -0.1 * t + -0.15 * W1 + 0.15 * W2, sd = 1) +
    node(
      "L3",
      t = 1,
      distr = "rbern",
      prob = plogis(-2.5 + -0.05 * W1 + -0.5 * W2 + -0.1 * L1[t] + -0.4 * L2[t])
    ) +
    node("L4", t = 1, distr = "rbern", prob = plogis(-3.5 + 0.15 * t)) +
    node(
      "L5",
      t = 1,
      distr = "rnorm",
      mean = -0.4 + -0.1 * t + -0.1 * W1 + 0.1 * W2 + 0.3 * L2[t],
      sd = 1
    ) +
    node(
      "A",
      t = 1,
      distr = "rbern",
      prob = plogis(
        -0.6 +
          0.05 * W1 +
          0.1 * W2 +
          -0.2 * W3 +
          0.025 * L1[t] +
          -0.05 * L2[t] +
          0.5 * L3[t] +
          0.15 * L4[t]
      )
    ) +
    node("C", t = 1, distr = "rbern", prob = plogis(-3.25 + 0.3 * t + -0.1 * L2[t])) +
    node(
      "D",
      t = 1,
      distr = "rbern",
      prob = plogis(
        -2.75 +
          -0.3 * t +
          0.3 * W1 +
          -0.4 * W2 +
          -0.25 * L2[t] +
          0.4 * L3[t] +
          0.6 * L4[t] +
          -0.15 * A[t]
      )
    ) +
    node(
      "Y",
      t = 1,
      distr = "rbern",
      prob = (1 - D[t]) *
        plogis(
          -3.5 +
            0.2 * t +
            0.2 * W1 +
            0.35 * W2 +
            -0.2 * L1[t] +
            -0.5 * L2[t] +
            -0.2 * L3[t] +
            0.1 * L4[t] +
            -0.5 * L5[t] +
            -0.1 * A[t]
        ),
      EFU = TRUE
    ) +

    ## Covariates at times 2+
    node(
      "L1",
      t = 2:max_time,
      distr = "rnorm",
      mean = 0.1 +
        -0.05 * t +
        -0.1 * W1 +
        0.2 * L1[t - 1] +
        -0.05 * L2[t - 1] +
        -0.2 * L3[t - 1] +
        -0.05 * A[t - 1],
      sd = 0.7
    ) +
    node(
      "L2",
      t = 2:max_time,
      distr = "rnorm",
      mean = -0.3 +
        -0.1 * t +
        -0.15 * W1 +
        0.15 * W2 +
        -0.5 * L3[t - 1] +
        0.1 * L5[t - 1] +
        -0.15 * A[t - 1],
      sd = 0.7
    ) +
    node(
      "L3",
      t = 2:max_time,
      distr = "rbern",
      prob = plogis(
        -2.5 + -0.05 * W1 + -0.5 * W2 + -0.1 * L1[t] + -0.4 * L2[t] + 100000 * L3[t - 1]
      )
    ) +
    node(
      "L4",
      t = 2:max_time,
      distr = "rbern",
      prob = plogis(-3.5 + 0.15 * t + 0.05 * L2[t - 1] + 100000 * L4[t - 1])
    ) +
    node(
      "L5",
      t = 2:max_time,
      distr = "rnorm",
      mean = -0.4 + -0.1 * t + -0.1 * W1 + 0.1 * W2 + 0.3 * L2[t] + 0.1 * L5[t - 1],
      sd = 0.7
    ) +

    ## Treatment and censoring at times 2+
    node(
      "A",
      t = 2,
      distr = "rbern",
      prob = plogis(
        -0.6 +
          0.05 * W1 +
          0.1 * W2 +
          -0.2 * W3 +
          0.025 * L1[t] +
          -0.05 * L2[t] +
          0.5 * L3[t] +
          0.15 * L4[t] +
          -0.05 * L2[t - 1] +
          -0.02 * L5[t - 1] +
          -0.02 * A[t - 1]
      ),
    ) +
    node(
      "A",
      t = 3,
      distr = "rbern",
      prob = plogis(
        -0.6 +
          0.05 * W1 +
          0.1 * W2 +
          -0.2 * W3 +
          0.025 * L1[t] +
          -0.05 * L2[t] +
          0.5 * L3[t] +
          0.15 * L4[t] +
          -0.05 * L2[t - 1] +
          -0.02 * L5[t - 1] +
          -0.02 * A[t - 1] +
          1 * A[t - 2]
      )
    ) +
    node(
      "A",
      t = 4:max_time,
      distr = "rbern",
      prob = plogis(
        -0.6 +
          0.05 * W1 +
          0.1 * W2 +
          -0.2 * W3 +
          0.025 * L1[t] +
          -0.05 * L2[t] +
          0.5 * L3[t] +
          0.15 * L4[t] +
          -0.05 * L2[t - 1] +
          -0.02 * L5[t - 1] +
          -0.02 * A[t - 1] +
          1 * A[t - 2] +
          -0.05 * L2[t - 3] +
          0.6 * A[t - 3]
      )
    ) +
    node(
      "C",
      t = 2:max_time,
      distr = "rbern",
      prob = plogis(
        -3.25 + 0.3 * t + -0.1 * L2[t] + -0.02 * L1[t - 1] + -0.02 * L2[t - 1] + -0.02 * L5[t - 1]
      ),
      EFU = TRUE
    ) +

    ## Outcome and death at times 2+
    node(
      "D",
      t = 2:max_time,
      distr = "rbern",
      prob = plogis(
        -2.75 +
          -0.3 * t +
          0.3 * W1 +
          -0.4 * W2 +
          -0.25 * L2[t] +
          0.4 * L3[t] +
          0.6 * L4[t] +
          -0.15 * A[t]
      )
    ) +
    node(
      "Y",
      t = 2,
      distr = "rbern",
      prob = (1 - D[t]) *
        plogis(
          -3.5 +
            0.2 * t +
            0.2 * W1 +
            0.35 * W2 +
            -0.2 * L1[t] +
            -0.5 * L2[t] +
            -0.2 * L3[t] +
            0.1 * L4[t] +
            -0.5 * L5[t] +
            -0.1 * A[t] +
            -0.02 * L1[t - 1] +
            -0.1 * A[t - 1]
        ),
      EFU = TRUE
    ) +
    node(
      "Y",
      t = 3,
      distr = "rbern",
      prob = (1 - D[t]) *
        plogis(
          -3.5 +
            0.2 * t +
            0.2 * W1 +
            0.35 * W2 +
            -0.2 * L1[t] +
            -0.5 * L2[t] +
            -0.2 * L3[t] +
            0.1 * L4[t] +
            -0.5 * L5[t] +
            -0.1 * A[t] +
            -0.02 * L1[t - 1] +
            -0.1 * A[t - 1] +
            -0.05 * A[t - 2]
        ),
      EFU = TRUE
    ) +
    node(
      "Y",
      t = 4:max_time,
      distr = "rbern",
      prob = (1 - D[t]) *
        plogis(
          -3.5 +
            0.2 * t +
            0.2 * W1 +
            0.35 * W2 +
            -0.2 * L1[t] +
            -0.5 * L2[t] +
            -0.2 * L3[t] +
            0.1 * L4[t] +
            -0.5 * L5[t] +
            -0.1 * A[t] +
            -0.02 * L1[t - 1] +
            -0.1 * A[t - 1] +
            -0.05 * A[t - 2] +
            -0.05 * L5[t - 3]
        ),
      EFU = TRUE
    )

  dag <- set.DAG(D)

  ## natural simulated data

  natural <- simobs(dag, n, rndseed = seed)
  natural <- impute_events(natural)

  if (!true_risk) {
    natural
  } else {
    ## Intervention node

    A1 <- node("A", t = 1:max_time, distr = "rbern", prob = 1)
    C0 <- node("C", t = 1:max_time, distr = "rbern", prob = 0)

    dag <- dag + action("A1", nodes = c(A1, C0))

    ## True risk

    sim_A1 <- sim(dag, actions = "A1", n = 1000000, rndseed = seed)

    sim_A1 <- lapply(sim_A1, \(x) as.data.frame(impute_events(x)))

    dag <- set.targetE(dag, outcome = "Y", t = max_time, param = "A1")

    true_risk <- eval.target(dag, data = sim_A1)$res

    setnames(natural, "ID", "id")
    list(data = natural, true_risk = true_risk)
  }
}

impute_events <- function(data) {
  data <- copy(as.data.table(data))
  max_t <- max(as.integer(gsub("C_", "", grep("^C_\\d+$", names(data), value = TRUE))))

  for (t in 1:max_t) {
    c_col <- paste0("C_", t)
    d_col <- paste0("D_", t)
    y_col <- paste0("Y_", t)

    if (t > 1) {
      prev_c <- paste0("C_", t - 1)
      prev_d <- paste0("D_", t - 1)
      prev_y <- paste0("Y_", t - 1)

      set(data, i = which(data[[prev_c]] == 1L), j = c_col, value = 1L)
      set(data, i = which(data[[prev_d]] == 1L), j = d_col, value = 1L)
      set(data, i = which(data[[prev_y]] == 1L), j = y_col, value = 1L)

      # Y/D end-of-follow-up: future C unobserved; Y also makes future D unobserved
      had_y <- which(data[[prev_y]] == 1L)
      set(data, i = had_y, j = c_col, value = NA)
      set(data, i = had_y, j = d_col, value = NA)

      had_d <- which(data[[prev_d]] == 1L)
      set(data, i = had_d, j = c_col, value = NA)
    }

    censored <- which(data[[c_col]] == 1L)
    set(data, i = censored, j = d_col, value = NA)
    set(data, i = censored, j = y_col, value = NA)

    died <- which(data[[d_col]] == 1L)
    set(data, i = died, j = y_col, value = 0L)
  }

  data
}
