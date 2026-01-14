dr_ice <- function(data, exposure, outcome, bl_covs, covs) {
  # For total effect, set outcome to 0 if death has occurred
  data[, Y := fifelse(D == 1 & !is.na(D), 0, Y)]

  # reverse censoring (C = 1 is uncensored)
  data[, C := 1 - C]

  # back to wide format
  tv_vars <- c("A", "Y", "C", "D", covs)

  # dcast each time-varying variable separately and merge
  id_formula <- paste(c("id", bl_covs), collapse = " + ")

  wide <- NULL
  for (var in tv_vars) {
    var_wide <- dcast(
      data,
      as.formula(paste(id_formula, "~ time")),
      value.var = var
    )
    # Rename time columns to AV{k}_{varname} format
    time_cols <- setdiff(names(var_wide), c("id", bl_covs))
    new_names <- paste0("AV", time_cols, "_", var)
    setnames(var_wide, time_cols, new_names)

    if (is.null(wide)) {
      wide <- var_wide
    } else {
      wide <- merge(wide, var_wide, by = c("id", bl_covs))
    }
  }
  data <- wide

  # arguments
  trt <- paste0("AV", c(3:10), "_A")
  outcomes <- paste0("AV", c(3:10), "_Y")
  cens <- paste0("AV", c(3:10), "_C")
  compete <- paste0("AV", c(3:10), "_D")
  time_vary <- lapply(c(3:10), \(k) {
    paste0("AV", k, "_", covs)
  })

  data <- data[AV1_C == 1 & AV1_Y == 0 & AV1_D == 0, ]

  # Remove rows with missing treatment/covariate data before censoring
  times <- c(3:10)
  outcome_cols <- paste0("AV", times, "_Y")
  compete_cols <- paste0("AV", times, "_D")
  cens_cols <- paste0("AV", times, "_C")
  check_vars <- c("A", covs)

  rows_to_keep <- rep(TRUE, nrow(data))
  for (i in seq_along(times)) {
    k <- times[i]

    # is_at_risk: no prior outcome or competing event
    if (i == 1) {
      at_risk <- rep(TRUE, nrow(data))
    } else {
      prior_Y_cols <- outcome_cols[1:(i - 1)]
      prior_D_cols <- compete_cols[1:(i - 1)]
      prior_Y <- rowSums(as.matrix(data[, ..prior_Y_cols]) == 1, na.rm = TRUE)
      prior_D <- rowSums(as.matrix(data[, ..prior_D_cols]) == 1, na.rm = TRUE)
      at_risk <- prior_Y == 0 & prior_D == 0
    }

    # observed at time - 1: not censored at prior times
    if (i == 1) {
      observed <- rep(TRUE, nrow(data))
    } else {
      prior_C_cols <- cens_cols[1:(i - 1)]
      observed <- rowSums(
        as.matrix(data[, ..prior_C_cols]) == 1,
        na.rm = FALSE
      ) ==
        (i - 1)
    }

    # Combined condition
    needs_data <- observed & at_risk

    # Check for missing in treatment and covariates at time k
    vars_at_k <- paste0("AV", k, "_", check_vars)
    has_missing <- !complete.cases(data[, ..vars_at_k])

    rows_to_keep <- rows_to_keep & !(needs_data & has_missing)
  }
  data <- data[rows_to_keep]

  # LMTP
  data <- as.data.frame(data)

  out <- lmtp_survival(
    data,
    trt = trt,
    outcome = outcomes,
    baseline = bl_covs,
    time_vary = time_vary,
    cens = cens,
    compete = compete,
    estimator = "lmtp_sdr",
    shift = NULL,
    k = Inf,
    mtp = FALSE,
    id = "id",
    learners_outcome = c("SL.glm", "SL.mean", "SL.glmnet"),
    learners_trt = c("SL.glm", "SL.mean", "SL.glmnet"),
    folds = 1
  )
  out
}
