# Compute standard errors based on influence curve
get_IF_SEs <- function(weights, preds, times, estimates) {
  n <- length(unique(weights$id))
  n_times <- length(times)

  out <- vector("list", n_times)

  for (iter in seq_len(n_times)) {
    time_value <- times[iter]
    IF0 <- IF(weights, preds, times, iter, "Y0")
    IF1 <- IF(weights, preds, times, iter, "Y1")

    # risk estimates
    risk0 <- estimates[time == time_value & estimand == "EYA", estimate]
    risk1 <- estimates[time == time_value & estimand == "EY1", estimate]

    # influence curve based variance
    IF_YA <- ife(risk0, IF0)
    IF_Y1 <- ife(risk1, IF1)

    # risk difference
    IF_RD <- IF_Y1 - IF_YA

    # risk ratio
    IF_RR <- exp(log(IF_Y1 / IF_YA))

    # combine into list
    ests <- list(IF_YA, IF_Y1, IF_RD, IF_RR)
    ests <- rbindlist(lapply(ests, tidy))

    out[[iter]] <- ests[, `:=`(time = time_value, estimand = c("EYA", "EY1", "RD", "RR"))]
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
