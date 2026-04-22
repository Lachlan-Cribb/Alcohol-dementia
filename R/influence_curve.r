# Compute standard errors based on influence curve
get_IF_SEs <- function(weights, preds, times, estimates) {
  n <- length(unique(weights$id))
  n_times <- length(times)

  out <- vector("list", n_times)

  for (iter in seq_len(n_times)) {
    time_value <- times[iter]
    IF0 <- IF(weights, preds, times, iter, "Y0")
    IF1 <- IF(weights, preds, times, iter, "Y1")

    risk0 <- estimates[time == time_value & estimand == "EYA", estimate]
    risk1 <- estimates[time == time_value & estimand == "EY1", estimate]

    se0 <- sd(IF0) / sqrt(n)
    se1 <- sd(IF1) / sqrt(n)

    rr_estimate <- risk1 / risk0
    IF_log_rr <- IF1 / risk1 - IF0 / risk0
    rr_log_se <- sd(IF_log_rr) / sqrt(n)
    se_rr <- rr_estimate * rr_log_se

    out[[iter]] <- data.table(
      time = time_value,
      estimand = c("EYA", "EY1", "RR"),
      estimate = c(risk0, risk1, rr_estimate),
      se = c(se0, se1, se_rr)
    )
  }

  rbindlist(out)
}

# Compute the efficient influence function for the time-smoothed TMLE estimate
IF <- function(weights, preds, times, horizon_pos, pseudo_outcome) {
  first_time <- times[1]

  get_weight_col <- function(outcome_name) {
    if (outcome_name == "Y0") "w_C" else "w_AC"
  }

  get_pred <- function(iter, time_value, col) {
    pred_dt <- preds[[iter]]
    values <- pred_dt[time == time_value, .(id, value = get(col))]
    setorder(values, id)
    values$value
  }

  get_weight <- function(time_value, weight_col) {
    values <- weights[time == time_value, .(id, value = get(weight_col))]
    setorder(values, id)
    values$value
  }

  base_term <- function() {
    final_preds <- get_pred(horizon_pos, first_time, pseudo_outcome)
    final_preds - mean(final_preds, na.rm = TRUE)
  }

  eif_increment <- function(k, weight_col) {
    pos <- horizon_pos - k + 1L
    time_k <- times[pos]
    weight_k <- get_weight(time_k, weight_col)

    left <- if (k == 1L) {
      get_pred(1L, times[horizon_pos], "Y")
    } else {
      get_pred(k - 1L, times[pos + 1L], pseudo_outcome)
    }

    right <- get_pred(k, time_k, pseudo_outcome)

    increment <- weight_k * (left - right)
    increment[is.na(increment)] <- 0
    increment
  }

  IF_val <- base_term()
  weight_col <- get_weight_col(pseudo_outcome)

  for (k in seq_len(horizon_pos)) {
    IF_val <- IF_val + eif_increment(k, weight_col)
  }

  IF_val
}
