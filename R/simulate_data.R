sim_data = function(n, times, coefs, interactions = NULL, max_lag = 1, abar = NULL) {
  # Time ordering: W, L(t), A(t), C(t+1), Y(t+1)
  # Coefficients are time-varying: coefs$<outcome>$<time>
  # Interactions are time-varying: interactions$<outcome>$<time>

  ## HELPER FUNCTIONS ##

  rexpit = function(x) rbinom(n = length(x), size = 1, prob = x)

  QW1 = function(n) rnorm(n)
  QW2 = function(n) rep(plogis(-1), n)
  QW3 = function(n) rnorm(n)

  get_predictor_names = function(max_lag) {
    base = c("intercept", "W1", "W2", "W3", "L1", "L2", "A")
    lags = character(0)
    for (lag in 1:max_lag) {
      lags = c(lags, paste0(c("L1", "L2", "A"), "_lag", lag))
    }
    c(base, lags)
  }

  apply_coefs = function(X, coef_vec) {
    result = rep(0, nrow(X))
    for (name in names(coef_vec)) {
      if (name %in% colnames(X)) {
        result = result + X[, name] * coef_vec[name]
      }
    }
    as.vector(result)
  }

  build_predictor_matrix = function(
    O,
    i,
    max_lag,
    n,
    current_L1 = NULL,
    current_L2 = NULL,
    current_A = NULL,
    interaction_terms = NULL
  ) {
    predictor_names = get_predictor_names(max_lag)
    X = matrix(0, nrow = n, ncol = length(predictor_names))
    colnames(X) = predictor_names

    # Intercept
    X[, "intercept"] = 1

    # Baseline covariates
    X[, "W1"] = O[, "W1"]
    X[, "W2"] = O[, "W2"]
    X[, "W3"] = O[, "W3"]

    # Current time-varying (if provided)
    if (!is.null(current_L1)) {
      X[, "L1"] = current_L1
    }
    if (!is.null(current_L2)) {
      X[, "L2"] = current_L2
    }
    if (!is.null(current_A)) {
      X[, "A"] = current_A
    }

    # Lagged values
    for (lag in 1:max_lag) {
      lag_time = i - lag
      if (lag_time >= 0) {
        X[, paste0("L1_lag", lag)] = O[, paste0("L1.", lag_time)]
        X[, paste0("L2_lag", lag)] = O[, paste0("L2.", lag_time)]
        X[, paste0("A_lag", lag)] = O[, paste0("A.", lag_time)]
      }
      # else: stays 0 (initialized)
    }

    # Add interaction terms if specified
    if (!is.null(interaction_terms) && length(interaction_terms) > 0) {
      for (int_term in interaction_terms) {
        vars = strsplit(int_term, ":")[[1]]
        if (length(vars) == 2 && all(vars %in% colnames(X))) {
          int_col = X[, vars[1]] * X[, vars[2]]
          X = cbind(X, int_col)
          colnames(X)[ncol(X)] = int_term
        }
      }
    }

    return(X)
  }

  get_coef = function(coefs, outcome, time) {
    coefs[[outcome]][[as.character(time)]]
  }

  get_interactions = function(interactions, outcome, time) {
    if (is.null(interactions) || is.null(interactions[[outcome]])) {
      return(NULL)
    }
    interactions[[outcome]][[as.character(time)]]
  }

  # Generation functions
  QY.t = function(prev_y, X, coef_vec) {
    linear_pred = apply_coefs(X, coef_vec)
    ifelse(prev_y == 1, 1, plogis(linear_pred))
  }

  QL1.t = function(X, coef_vec) {
    linear_pred = apply_coefs(X, coef_vec)
    linear_pred - rnorm(nrow(X), sd = 0.5)
  }

  QL2.t = function(X, coef_vec) {
    linear_pred = apply_coefs(X, coef_vec)
    linear_pred - rnorm(nrow(X), sd = 0.5)
  }

  gA.t = function(X, coef_vec, prev_a) {
    linear_pred = apply_coefs(X, coef_vec)
    ifelse(prev_a == 1, 1, plogis(linear_pred))
  }

  gC.t = function(prev_c, X, coef_vec) {
    linear_pred = apply_coefs(X, coef_vec)
    ifelse(prev_c == 1, 1, plogis(linear_pred))
  }

  ## VALIDATION ##

  required_outcomes = c("L1", "L2", "A", "C", "Y")

  # Check times > 0

  if (times == 0) {
    stop("times has to be greater than 0")
  }

  # Check abar length
  if (!is.null(abar) & length(abar) != (times + 1)) {
    stop("abar has to be either NULL or length of times + 1")
  }

  # Check all outcomes present in coefs

  if (!all(required_outcomes %in% names(coefs))) {
    missing = setdiff(required_outcomes, names(coefs))
    stop("coefs missing entries for: ", paste(missing, collapse = ", "))
  }

  # Check all time points present for each outcome
  for (outcome in required_outcomes) {
    required_times = as.character(0:times)
    available_times = names(coefs[[outcome]])
    if (!all(required_times %in% available_times)) {
      missing = setdiff(required_times, available_times)
      stop("coefs$", outcome, " missing time points: ", paste(missing, collapse = ", "))
    }
  }

  # Validate interactions structure if provided
  if (!is.null(interactions)) {
    for (outcome in names(interactions)) {
      if (!(outcome %in% required_outcomes)) {
        stop("interactions contains unknown outcome: ", outcome)
      }
      required_times = as.character(0:times)
      available_times = names(interactions[[outcome]])
      if (!all(required_times %in% available_times)) {
        missing = setdiff(required_times, available_times)
        stop("interactions$", outcome, " missing time points: ", paste(missing, collapse = ", "))
      }
    }
  }

  ## INITIALIZATION ##

  g.matrix = matrix(ncol = times + 1, nrow = n, dimnames = list(NULL, paste0("A.", 0:times)))
  c.matrix = matrix(ncol = times + 1, nrow = n, dimnames = list(NULL, paste0("C.", 0:times)))

  o.names = NULL
  for (i in 0:times) {
    o.names = c(o.names, paste0(c("L1", "L2", "A", "C", "Y"), ".", i))
  }
  O = matrix(
    nrow = n,
    ncol = length(o.names) + 3,
    dimnames = list(NULL, c("W1", "W2", "W3", o.names))
  )

  ## OBSERVED VALUES ##

  O[, "W1"] = QW1(n)
  O[, "W2"] = rexpit(QW2(n))
  O[, "W3"] = QW3(n)

  for (i in 0:times) {
    if (i == 0) {
      # L1(0): no current values yet, only lags (all 0 at i=0)
      X_L1 = build_predictor_matrix(
        O,
        i,
        max_lag,
        n,
        interaction_terms = get_interactions(interactions, "L1", 0)
      )
      O[, "L1.0"] = QL1.t(X_L1, get_coef(coefs, "L1", 0))

      # L2(0): include current L1
      X_L2 = build_predictor_matrix(
        O,
        i,
        max_lag,
        n,
        current_L1 = O[, "L1.0"],
        interaction_terms = get_interactions(interactions, "L2", 0)
      )
      O[, "L2.0"] = QL2.t(X_L2, get_coef(coefs, "L2", 0))

      # A(0): include current L1, L2
      X_A = build_predictor_matrix(
        O,
        i,
        max_lag,
        n,
        current_L1 = O[, "L1.0"],
        current_L2 = O[, "L2.0"],
        interaction_terms = get_interactions(interactions, "A", 0)
      )
      g.matrix[, "A.0"] = gA.t(X_A, get_coef(coefs, "A", 0), prev_a = rep(0, n))
      if (is.null(abar)) {
        O[, "A.0"] = rexpit(g.matrix[, "A.0"])
      } else {
        O[, "A.0"] = rep(abar[1], n)
      }

      # C(0) = 0, Y(0) = 0
      c.matrix[, "C.0"] = 0
      O[, "C.0"] = rep(0, n)
      O[, "Y.0"] = rep(0, n)
    } else if (i <= times) {
      # Check for previously dead or censored
      dead_prev = O[, paste0("Y.", i - 1)] == 1
      dead_prev[is.na(dead_prev)] = FALSE

      censored_prev = O[, paste0("C.", i - 1)] == 1
      censored_prev[is.na(censored_prev)] = FALSE

      unavailable = dead_prev | censored_prev

      # prev_a for gA.t (handle NA)
      prev_a = O[, paste0("A.", i - 1)]
      prev_a[is.na(prev_a)] = 0

      # L1(i)
      X_L1 = build_predictor_matrix(
        O,
        i,
        max_lag,
        n,
        interaction_terms = get_interactions(interactions, "L1", i)
      )
      O[, paste0("L1.", i)] = QL1.t(X_L1, get_coef(coefs, "L1", i))
      O[unavailable, paste0("L1.", i)] = NA

      # L2(i): include current L1
      X_L2 = build_predictor_matrix(
        O,
        i,
        max_lag,
        n,
        current_L1 = O[, paste0("L1.", i)],
        interaction_terms = get_interactions(interactions, "L2", i)
      )
      O[, paste0("L2.", i)] = QL2.t(X_L2, get_coef(coefs, "L2", i))
      O[unavailable, paste0("L2.", i)] = NA

      # A(i): include current L1, L2
      X_A = build_predictor_matrix(
        O,
        i,
        max_lag,
        n,
        current_L1 = O[, paste0("L1.", i)],
        current_L2 = O[, paste0("L2.", i)],
        interaction_terms = get_interactions(interactions, "A", i)
      )
      g.matrix[, paste0("A.", i)] = gA.t(X_A, get_coef(coefs, "A", i), prev_a = prev_a)
      if (is.null(abar)) {
        O[, paste0("A.", i)] = rexpit(g.matrix[, paste0("A.", i)])
      } else {
        O[, paste0("A.", i)] = rep(abar[i + 1], n)
      }
      O[unavailable, paste0("A.", i)] = NA

      # C(i): include current L1, L2, A
      prev_c = O[, paste0("C.", i - 1)]
      prev_c[is.na(prev_c)] = 0
      X_C = build_predictor_matrix(
        O,
        i,
        max_lag,
        n,
        current_L1 = O[, paste0("L1.", i)],
        current_L2 = O[, paste0("L2.", i)],
        current_A = O[, paste0("A.", i)],
        interaction_terms = get_interactions(interactions, "C", i)
      )
      c.matrix[, paste0("C.", i)] = gC.t(prev_c, X_C, get_coef(coefs, "C", i))
      O[, paste0("C.", i)] = rexpit(c.matrix[, paste0("C.", i)])
      O[dead_prev, paste0("C.", i)] = NA
      O[censored_prev, paste0("C.", i)] = 1

      # Y(i): include current L1, L2, A (but not C)
      prev_y = O[, paste0("Y.", i - 1)]
      prev_y[is.na(prev_y)] = 0
      X_Y = build_predictor_matrix(
        O,
        i,
        max_lag,
        n,
        current_L1 = O[, paste0("L1.", i)],
        current_L2 = O[, paste0("L2.", i)],
        current_A = O[, paste0("A.", i)],
        interaction_terms = get_interactions(interactions, "Y", i)
      )
      O[, paste0("Y.", i)] = rexpit(QY.t(prev_y, X_Y, get_coef(coefs, "Y", i)))
      O[censored_prev, paste0("Y.", i)] = NA

      # If censored at current time, Y is NA
      O[O[, paste0("C.", i)] == 1, paste0("Y.", i)] = NA
    }
  }

  O = data.frame(O)
  O$Y.0 = NULL

  return(list(O = O, g.matrix = g.matrix, c.matrix = c.matrix))
}
