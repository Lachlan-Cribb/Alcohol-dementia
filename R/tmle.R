tmle <- function(
  data,
  time_fixed_covs,
  time_varying_covs,
  exposure = NULL,
  cens = NULL,
  compete = NULL,
  outcome = NULL,
  id_col = "id",
  num_lags = Inf,
  learners = "SL.glm",
  folds = 10,
  trim = 0.95,
  discrete = FALSE
) {
  # If outcome parameters provided, prepare data; otherwise assume already prepared
  if (!is.null(outcome)) {
    data <- prepare_for_est(
      data,
      exposure = exposure,
      cens = cens,
      compete = compete,
      outcome = outcome,
      time_fixed_covs = time_fixed_covs,
      time_varying_covs = time_varying_covs,
      id_col = id_col
    )
  }

  outcome_vars <- grep("^Y_[0-9]+$", names(data), value = TRUE)

  # skip year 2 in real data but not sim data
  if (!is.null(outcome)) {
    times <- c(1, 3:length(outcome_vars))
    data <- data[, !c("A_2", "C_1", "D_1", "Y_1")]
  } else {
    times <- seq_len(length(outcome_vars))
  }

  # arguments - use anchored patterns to avoid matching CVD_* as D_*
  trt_vars <- grep("^A_[0-9]+$", names(data), value = TRUE)
  outcome_vars <- grep("^Y_[0-9]+$", names(data), value = TRUE)
  cens_vars <- grep("^C_[0-9]+$", names(data), value = TRUE)
  compete_vars <- grep("^D_[0-9]+$", names(data), value = TRUE)

  time_vary <- lapply(times, \(k) paste0(time_varying_covs, "_", k))

  # reverse censoring (C = 1 is uncensored)
  data[, (cens_vars) := lapply(.SD, \(x) 1 - x), .SDcols = cens_vars]

  data <- as.data.frame(data)

  # Helper for LMTP estimation
  run_lmtp <- function(shift) {
    lmtp_survival(
      data,
      trt = trt_vars,
      outcome = outcome_vars,
      baseline = time_fixed_covs,
      time_vary = time_vary,
      cens = cens_vars,
      compete = compete_vars,
      shift = shift,
      k = num_lags,
      learners_outcome = learners,
      learners_trt = learners,
      estimator = "lmtp_tmle",
      mtp = FALSE,
      folds = folds,
      control = lmtp_control(.discrete = discrete, .trim = trim)
    )
  }

  list(
    exposure = exposure,
    reference = run_lmtp(shift = NULL),
    intervention = run_lmtp(shift = static_binary_on)
  )
}

# Function for pooling across imputed datasets
pool_lmtp <- function(fits) {
  fit_names <- names(fits)
  branch_id <- sub("_(exposure|reference|intervention)$", "", fit_names)
  ids <- branch_id[grepl("_exposure$", fit_names)]

  result <- rbindlist(lapply(ids, \(id) {
    exposure <- fits[[paste0(id, "_exposure")]]
    ref_fit <- fits[[paste0(id, "_reference")]]
    int_fit <- fits[[paste0(id, "_intervention")]]

    rbindlist(
      list(
        tidy_risk(ref_fit, exposure, "EYA"),
        tidy_risk(int_fit, exposure, "EY1"),
        tidy_rr(int_fit, ref_fit, exposure)
      ),
      use.names = TRUE
    )
  }))

  result[, `:=`(outcome = "Cind", method = "tmle_SL")]
  result[, estimand := factor(estimand, levels = c("EYA", "EY1", "RR"))]
  setorder(result, exposure, time, estimand)
  result[, estimand := as.character(estimand)]

  # Rubin's rules to pool across imputations
  pool_rubin(result)
}

# Extracting risk estimates from lmtp fits
tidy_risk <- function(fit, exposure, estimand) {
  out <- as.data.table(lmtp::tidy(fit))
  setnames(
    out,
    c("std.error", "conf.low", "conf.high"),
    c("se", "conf_low", "conf_high")
  )
  out[, `:=`(
    exposure = exposure,
    estimand = estimand,
    estimate = 1 - estimate,
    conf_low = 1 - conf_high,
    conf_high = 1 - conf_low
  )]
  out[]
}

# Extracting risk ratios from lmtp fits
tidy_rr <- function(int_fit, ref_fit, exposure) {
  rr <- lapply(seq_along(int_fit), \(time) {
    int_estimate <- int_fit[[time]]$estimate
    ref_estimate <- ref_fit[[time]]$estimate

    eif_dt <- merge(
      data.table(id = ref_estimate@id, eif_ref = ref_estimate@eif),
      data.table(id = int_estimate@id, eif_int = int_estimate@eif),
      by = "id"
    )

    risk_ref <- 1 - ref_estimate@x
    risk_int <- 1 - int_estimate@x
    rr_estimate <- risk_int / risk_ref
    rr_eif <- -eif_dt$eif_int / risk_ref + risk_int * eif_dt$eif_ref / risk_ref^2

    out <- as.data.table(
      tidy(
        ife(
          x = rr_estimate,
          eif = rr_eif,
          id = eif_dt$id,
          critical_value = ref_estimate@critical_value
        )
      )
    )
    setnames(
      out,
      c("std.error", "conf.low", "conf.high"),
      c("se", "conf_low", "conf_high")
    )
    out[, `:=`(time = time, exposure = exposure, estimand = "RR")]
    out[]
  })

  rbindlist(rr)
}
