dr_ice <- function(data, exposure, outcome, bl_covs, covs) {
  # shift censoring, outcome, and competing event back one
  for (k in 2:11) {
    Y_var <- paste0("AV", k, "_", outcome)
    Y_var_prev <- paste0("AV", k - 1, "_", outcome)
    D_var <- paste0("AV", k, "_", outcome, "_Compete")
    D_var_prev <- paste0("AV", k - 1, "_", outcome, "_Compete")
    C_var <- paste0("AV", k, "_", outcome, "_Cens")
    C_var_prev <- paste0("AV", k - 1, "_", outcome, "_Cens")
    data[, (Y_var_prev) := get(Y_var)]
    data[, (D_var_prev) := get(D_var)]
    data[, (C_var_prev) := get(C_var)]
  }

  # set AV2

  # for total effect, set Y to 0 after event occurs
  for (k in 1:10) {
    Y_var <- paste0("AV", k, "_", outcome)
    D_var <- paste0("AV", k, "_", outcome, "_Compete")
    data[, (Y_var) := ifelse(get(D_var) == 1, 0, get(Y_var))]
  }

  # reverse censoring (C = 1 is uncensored)
  for (k in 1:10) {
    C_var <- paste0("AV", k, "_", outcome, "_Cens")
    data[, (C_var) := 1 - get(C_var)]
  }

  # arguments
  trt <- paste0("AV", c(3:10), "_", exposure)
  outcomes <- paste0("AV", c(3:10), "_", outcome)
  cens <- paste0("AV", c(3:10), "_", outcome, "_Cens")
  compete <- paste0("AV", c(3:10), "_", outcome, "_Compete")
  time_vary <- lapply(c(3:10), \(k) {
    paste0("AV", k, "_", covs)
  })

  # Remove uncensored observations with missing data
  tv_vars <- unlist(time_vary)
  time_flags <- matrix(FALSE, nrow = nrow(data), ncol = length(cens))
  times <- c(3:10)
  for (i in seq_along(times)) {
    k <- times[i]
    cens_var <- cens[i]
    outcome_var <- outcomes[i]
    vars_at_k <- c(
      trt[i],
      outcome_var,
      tv_vars[grep(paste0("AV", k, "_"), tv_vars)]
    )
    uncensored <- !is.na(data[[cens_var]]) & data[[cens_var]] == 1
    has_missing <- !complete.cases(data[, ..vars_at_k])
    time_flags[, i] <- uncensored & has_missing
  }
  data <- data[rowSums(time_flags) == 0, ]

  # LMTP
  data <- as.data.frame(data)

  out <- lmtp_sdr(
    data,
    trt = trt,
    outcome = outcomes,
    baseline = bl_covs,
    time_vary = time_vary,
    cens = cens,
    compete = compete,
    shift = static_binary_on,
    k = Inf,
    mtp = FALSE,
    outcome_type = "survival",
    id = "shared_monash_id",
    learners_outcome = "SL.mean",
    learners_trt = "SL.mean",
    folds = 2
  )
  out
}
