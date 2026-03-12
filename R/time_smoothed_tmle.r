# ICE g-formula
smoothed_tmle <- function(
  data,
  baseline_covs,
  time_varying_covs,
  exposure = NULL,
  cens = NULL,
  compete = NULL,
  outcome = NULL,
  id_col = "id",
  has_competing_events = TRUE,
  skip_AV2 = TRUE,
  total_effect = TRUE,
  shift_events_forward_one = TRUE,
  num_lags = NULL,
  superlearner = FALSE,
  learners = NULL
) {
  # If outcome parameters provided, prepare data; otherwise assume already prepared
  if (!is.null(outcome)) {
    data <- prepare_for_est(
      data,
      exposure = exposure,
      cens = cens,
      compete = compete,
      outcome = outcome,
      baseline_covs = baseline_covs,
      time_varying_covs = time_varying_covs,
      id_col = id_col
    )
  }

  # dataset to long (person period) format
  data <- wide_to_long(
    data = data,
    baseline_covs = baseline_covs,
    time_varying_covs = time_varying_covs,
    at_risk_conditional = FALSE,
    skip_AV2 = skip_AV2,
    shift_events_forward_one = shift_events_forward_one,
    has_competing_events = has_competing_events
  )
  max_time <- length(unique(data$time))

  # If direct effect, treat death as censoring
  if (!total_effect && has_competing_events) {
    data[, C := fifelse(D == 1 & !is.na(D), 1, C)]
    data[, Y := fifelse(C == 1 & !is.na(C), NA, Y)]
    data[, D := fifelse(C == 1 & !is.na(C), NA, D)]
  }

  # reverse censoring and outcome (for consistency with Diaz paper)
  data[, `:=`(C = 1 - C, Y = 1 - Y)]

  # set uncensored (C=1) if event or competing event occurred — observed, not censored
  if (has_competing_events) {
    data[, C := fcase(D == 1 | Y == 0, 1, default = C)]
  } else {
    data[, C := fifelse(Y == 0, 1, C)]
  }

  # s for tracking iterations (see Sussman paper)
  data[, s := time]

  # add lags to data
  if (has_competing_events) {
    data <- create_lags(data, c(time_varying_covs, c("A", "D")), fill = 0)
  } else {
    data <- create_lags(data, c(time_varying_covs, c("A")), fill = 0)
  }
  data <- create_lags(data, c("C", "Y"), fill = 1)

  # set up number of lags for each covariate
  if (!is.null(num_lags)) {
    names(num_lags) <- time_varying_covs
  }

  ## First estimate propensity scores from pooled over time dataset
  C_covs <- c(time_varying_covs, "A")
  data <- estimate_g(
    data,
    baseline_covs,
    time_varying_covs,
    C_covs,
    max_time,
    num_lags,
    superlearner = superlearner,
    learners = learners,
    has_competing_events = has_competing_events
  )

  # add lags of weights to data
  data <- create_lags(data, c("w_C", "w_AC"), fill = 1)

  ## First iteration (innermost expectation)
  tv_covs <- c(time_varying_covs, "A")

  ## fit model for observations that are at risk and uncensored
  if (has_competing_events) {
    at_risk <- data$C == 1 & data$lag1_Y == 1 & data$lag1_D == 0
  } else {
    at_risk <- data$C == 1 & data$lag1_Y == 1
  }
  if (superlearner) {
    model <- fit_ensemble(
      data[at_risk],
      "Y",
      baseline_covs,
      tv_covs,
      iter = 0,
      n_lags = num_lags,
      learners = learners,
      family = binomial()
    )
    print(paste0("outcome at iter 0: ", paste0(names(model$coef), " ", model$coef)))
  } else {
    form <- outcome_form("s", "Y", baseline_covs, tv_covs, max_time, n_lags = num_lags)
    model <- glm(form, data = data[at_risk], family = quasibinomial())
  }

  # predict for those at risk and uncensored at previous time
  observed <- data$lag1_C == 1
  if (has_competing_events) {
    at_risk <- observed & data$lag1_Y == 1 & data$lag1_D == 0
  } else {
    at_risk <- observed & data$lag1_Y == 1
  }
  at_risk[is.na(at_risk)] <- TRUE
  data[at_risk, Y0_1 := predict_and_update(data[at_risk], outcome = "Y", iter = 0, model)]
  data[
    at_risk,
    Y1_1 := predict_and_update(data[at_risk], outcome = "Y", iter = 0, model, intervention = 1)
  ]

  # set pseudo outcome to 0 if previous event and to 1 if previous competing event
  if (has_competing_events) {
    data[observed, Y0_1 := fcase(lag1_Y == 0, 0, lag1_D == 1, 1, default = Y0_1)]
    data[observed, Y1_1 := fcase(lag1_Y == 0, 0, lag1_D == 1, 1, default = Y1_1)]
  } else {
    data[observed, Y0_1 := fifelse(lag1_Y == 0, 0, Y0_1)]
    data[observed, Y1_1 := fifelse(lag1_Y == 0, 0, Y1_1)]
  }

  # Loop through time points
  times <- seq_along(unique(data$time))
  # list to store survival estimates
  surv <- list()

  for (l in times) {
    # predicted outcomes for current iteration
    Y0 <- paste0("Y0_", l)
    Y1 <- paste0("Y1_", l)
    # predicted outcomes for next iteration
    Y0_n <- paste0("Y0_", l + 1)
    Y1_n <- paste0("Y1_", l + 1)

    # risk summary
    surv[[l]] <- data.table(
      Y0 = mean(data[s == 1, get(paste0("Y0_", l))]),
      Y1 = mean(data[s == 1, get(paste0("Y1_", l))])
    )

    if (l < max_time) {
      data[, s := time - l]

      # Get lagged indicators for at-risk status and events
      if (has_competing_events) {
        data[, `:=`(
          C_s = get(paste0("lag", l + 1, "_C")),
          C_s1 = get(paste0("lag", l, "_C")),
          Y_s = get(paste0("lag", l + 1, "_Y")),
          D_s = get(paste0("lag", l + 1, "_D"))
        )]
      } else {
        data[, `:=`(
          C_s = get(paste0("lag", l + 1, "_C")),
          C_s1 = get(paste0("lag", l, "_C")),
          Y_s = get(paste0("lag", l + 1, "_Y"))
        )]
      }

      # Fit models for those at risk and uncensored
      if (has_competing_events) {
        at_risk <- data$C_s1 == 1 & data$Y_s == 1 & data$D_s == 0
      } else {
        at_risk <- data$C_s1 == 1 & data$Y_s == 1
      }
      if (superlearner) {
        model0 <- fit_ensemble(
          data[at_risk & s > 0],
          Y0,
          baseline_covs,
          tv_covs,
          iter = l,
          n_lags = num_lags,
          learners = learners
        )
        model1 <- fit_ensemble(
          data[at_risk & s > 0],
          Y1,
          baseline_covs,
          tv_covs,
          iter = l,
          n_lags = num_lags,
          learners = learners
        )
        print(paste0("outcome at iter ", l, ": ", paste0(names(model1$coef), " ", model1$coef)))
      } else {
        # model formulas
        form0 <- outcome_form("s", Y0, baseline_covs, tv_covs, max_time, l, n_lags = num_lags)
        form1 <- update(form0, as.formula(paste0(Y1, " ~ .")))
        model0 <- glm(form0, data = data[at_risk & s > 0], family = quasibinomial())
        model1 <- glm(form1, data = data[at_risk & s > 0], family = quasibinomial())
      }

      # predict for those at risk and uncensored at previous time
      observed <- data$C_s == 1
      if (has_competing_events) {
        at_risk <- observed & data$Y_s == 1 & data$D_s == 0
      } else {
        at_risk <- observed & data$Y_s == 1
      }
      at_risk[is.na(at_risk)] <- TRUE
      data[
        at_risk & s > 0,
        (Y0_n) := predict_and_update(data[at_risk & s > 0], outcome = Y0, iter = l, model0)
      ]
      data[
        at_risk & s > 0,
        (Y1_n) := predict_and_update(
          data[at_risk & s > 0],
          outcome = Y1,
          iter = l,
          model1,
          intervention = 1
        )
      ]

      # set pseudo outcome to 0 if previous event and to 1 if previous competing event
      if (has_competing_events) {
        data[observed & s > 0, (Y0_n) := fcase(Y_s == 0, 0, D_s == 1, 1, default = get(Y0_n))]
        data[observed & s > 0, (Y1_n) := fcase(Y_s == 0, 0, D_s == 1, 1, default = get(Y1_n))]
      } else {
        data[observed & s > 0, (Y0_n) := fifelse(Y_s == 0, 0, get(Y0_n))]
        data[observed & s > 0, (Y1_n) := fifelse(Y_s == 0, 0, get(Y1_n))]
      }
    }
  }

  ## IF based confidence intervals
  CIs <- get_IF_CIs(data)

  ## Organise and return results
  method <- if (!superlearner) {
    "smoothed_tmle"
  } else {
    "smoothed_tmle_SL"
  }
  result <- rbindlist(surv)
  result[, time := seq_len(.N)]
  result[, `:=`(Y1 = 1 - Y1, Y0 = 1 - Y0)]
  result[, RR := Y1 / Y0]
  result <- melt(result, id.vars = "time", value.name = "estimate", variable.name = "estimand")
  result[, estimand := as.character(estimand)]
  result[, estimand := fcase(estimand == "Y0", "EYA", estimand == "Y1", "EY1", default = estimand)]
  result[, `:=`(method = method, exposure = exposure, outcome = outcome)]
  result <- merge(result, CIs)
  result[, `:=`(conf_low = estimate - 1.96 * se, conf_high = estimate + 1.96 * se)]
  setorder(result, time)
  result[, .(exposure, outcome, method, time, estimand, estimate, se, conf_low, conf_high)]
}

predict_and_update <- function(
  data,
  outcome,
  iter,
  model,
  intervention = NULL
) {
  updated_preds <- vector("numeric", nrow(data))
  for (i in seq_len(max(data$s))) {
    time_i <- data$s == i
    time_subset <- copy(data[time_i])
    newdata <- copy(time_subset)

    # intervene on all A's from previous time points
    if (iter == 0 && i == 1) {
      intervene_cols <- "A"
    } else if (iter == 0 && i > 1) {
      intervene_cols <- c("A", paste0("lag", 1:(i - 1), "_A"))
    } else {
      intervene_cols <- paste0("lag", iter:(iter + i - 1), "_A")
    }
    # Set treatment to 1 for "always treat" intervention
    if (!is.null(intervention)) {
      if (iter == 0) {
        weights <- time_subset$w_AC
      } else {
        weights <- time_subset[[paste0("lag", iter, "_w_AC")]]
      }
      newdata[, (intervene_cols) := intervention]
    } else {
      # leave treatment unchanged for natural course
      if (iter == 0) {
        weights <- time_subset$w_C
      } else {
        weights <- time_subset[[paste0("lag", iter, "_w_C")]]
      }
    }
    if (inherits(model, "SuperLearner")) {
      sl_newdata <- as.data.frame(newdata[, model$varNames, with = FALSE])
      time_subset[, Q1 := predict(model, newdata = sl_newdata)$pred]
    } else {
      time_subset[, Q1 := predict(model, newdata = newdata, type = "response")]
    }
    # updating model
    update_mod <- glm(
      as.formula(paste0(outcome, " ~ 1 + offset(qlogis(Q1))")),
      data = time_subset,
      weights = weights,
      family = quasibinomial()
    )
    updated_preds[time_i] <- predict(update_mod, newdata = time_subset, type = "response")
  }
  updated_preds
}

estimate_g <- function(
  data,
  baseline_covs,
  A_covs,
  C_covs,
  max_time,
  n_lags = NULL,
  superlearner,
  learners,
  truncate_threshold = 0.05,
  has_competing_events = TRUE
) {
  # subset that is uncensored and at risk at previous time
  if (has_competing_events) {
    observed <- data$lag1_C == 1 & data$lag1_Y == 1 & data$lag1_D == 0
  } else {
    observed <- data$lag1_C == 1 & data$lag1_Y == 1
  }

  # Treatment model: P(A_k = 1 | k, Abar, Lbar)
  if (superlearner) {
    A_model <- fit_ensemble(
      data[observed],
      "A",
      baseline_covs,
      c(A_covs, "A"),
      iter = 0,
      n_lags = n_lags,
      learners = learners,
      family = binomial()
    )
    sl_newdata <- as.data.frame(data[observed][, A_model$varNames, with = FALSE])
    data[observed, prob_A := predict(A_model, newdata = sl_newdata, onlySL = TRUE)$pred]
    print(paste0("treatment fit: ", paste0(names(A_model$coef), " ", A_model$coef)))
  } else {
    A_lags <- paste0("lag", 1:(max_time - 1), "_A")
    A_form <- outcome_form("s", "A", baseline_covs, A_covs, max_time, n_lags = n_lags)
    A_form <- update(A_form, reformulate(c(".", A_lags)))
    A_model <- glm(A_form, data = data[observed], family = binomial())
    data[observed, prob_A := predict(A_model, newdata = data[observed], type = "response")]
  }

  # Censoring model: P(C_k = 1 | k, Abar, Lbar)
  if (superlearner) {
    C_model <- fit_ensemble(
      data[observed],
      "C",
      baseline_covs,
      C_covs,
      iter = 0,
      n_lags = n_lags,
      learners = learners,
      family = binomial()
    )
    sl_newdata <- as.data.frame(data[observed][, C_model$varNames, with = FALSE])
    data[observed, prob_C := predict(C_model, newdata = sl_newdata, onlySL = TRUE)$pred]
  } else {
    C_form <- outcome_form("s", "C", baseline_covs, C_covs, max_time, iter = 0, n_lags = n_lags)
    C_model <- glm(C_form, data = data[observed], family = binomial())
    data[observed, prob_C := predict(C_model, newdata = data[observed], type = "response")]
  }

  # Calculate truncated weights
  data[, w_C := pmin(cumprod(C / prob_C), 1 / truncate_threshold), by = id]
  data[, w_AC := pmin(cumprod((A * C) / (prob_A * prob_C)), 1 / truncate_threshold), by = id]

  data[]
}

get_IF_CIs <- function(data) {
  max_time <- max(data$time)
  n <- length(unique(data$id))
  results <- list()

  for (tau in seq_len(max_time)) {
    d <- data[time == tau]

    IF0 <- compute_IF(d, tau, prefix = "Y0", weight_col = "w_C")
    IF1 <- compute_IF(d, tau, prefix = "Y1", weight_col = "w_AC")

    se0 <- sd(IF0, na.rm = TRUE) / sqrt(n) # natural course
    se1 <- sd(IF1, na.rm = TRUE) / sqrt(n) # intervention

    # Point estimates (reversed coding: Y=1 means survived → flip to event scale)
    psi0 <- 1 - mean(d[[paste0("Y0_", tau)]], na.rm = TRUE)
    psi1 <- 1 - mean(d[[paste0("Y1_", tau)]], na.rm = TRUE)

    # RR = psi1/psi0 on event scale; delta method using negated IFs (1-Y flip)
    IF_RR <- IF1 / psi0 - psi1 * IF0 / psi0^2
    se_RR <- sd(IF_RR, na.rm = TRUE) / sqrt(n)

    results[[tau]] <- data.table(
      time = tau,
      estimand = c("EYA", "EY1", "RR"),
      se = c(se0, se1, se_RR)
    )
  }

  rbindlist(results)
}

compute_IF <- function(d, tau, prefix, weight_col) {
  # Base term: Y_0 - mean(Y_0) where Y_0 = fully iterated pseudo outcome
  base <- d[[paste0(prefix, "_", tau)]]
  IF_val <- base - mean(base, na.rm = TRUE)

  # sum_{k=0}^{tau-1} w_{tau-k} * (Y0_k - Y0_{k+1})
  # k=0: w_tau * (Y - Y0_1), k=1: w_{tau-1} * (Y0_1 - Y0_2), ...
  for (k in seq(0, tau - 1)) {
    # Weight at actual time (tau-k): lag{k} at time=tau row
    w <- if (k == 0) d[[weight_col]] else d[[paste0("lag", k, "_", weight_col)]]

    # Left side: observed Y at k=0, pseudo outcome Y0_k otherwise
    left <- if (k == 0) d$Y else d[[paste0(prefix, "_", k)]]

    # Right side: Y0_{k+1}
    right <- d[[paste0(prefix, "_", k + 1)]]

    diff <- left - right
    diff[is.na(diff)] <- 0
    w[is.na(w)] <- 0

    IF_val <- IF_val + w * diff
  }

  IF_val
}
