validate_sf12_items <- function(X, item_cols, bounds, suppress_warnings = FALSE) {
  all_na_cols <- character(0)
  bad_ranges <- list()
  for (col in item_cols) {
    vals <- X[[col]]
    non_na <- vals[!is.na(vals)]
    if (length(non_na) == 0L) {
      all_na_cols <- c(all_na_cols, col)
      next
    }
    expected <- bounds[[col]]
    if (is.null(expected)) {
      next
    }
    min_v <- min(non_na)
    max_v <- max(non_na)
    if (min_v < expected[1] || max_v > expected[2]) {
      bad_ranges[[col]] <- c(min = min_v, max = max_v, low = expected[1], high = expected[2])
    }
  }

  if (!suppress_warnings && length(all_na_cols) > 0L) {
    warning("SF12 items all NA: ", paste(all_na_cols, collapse = ", "))
  }
  if (length(bad_ranges) > 0L) {
    bad_msg <- vapply(
      names(bad_ranges),
      function(col) {
        rng <- bad_ranges[[col]]
        sprintf(
          "%s: [%s, %s] expected [%s, %s]",
          col,
          rng["min"],
          rng["max"],
          rng["low"],
          rng["high"]
        )
      },
      character(1)
    )
    stop("SF12 values out of range: ", paste(bad_msg, collapse = "; "))
  }
}

sf12 <- function(visit, df, id_col = "shared_monash_id") {
  df <- as.data.table(copy(df))
  cols <- c(id_col, paste0(visit, "_", "Qol", 1:12))
  missing_cols <- setdiff(cols, names(df))
  if (length(missing_cols) > 0) {
    stop("Missing SF12 columns: ", paste(missing_cols, collapse = ", "))
  }
  X <- df[, ..cols]
  setnames(
    X,
    cols,
    c(
      id_col,
      "I1",
      "I2A",
      "I2B",
      "I3A",
      "I3B",
      "I4A",
      "I4B",
      "I5",
      "I6A",
      "I6B",
      "I6C",
      "I7"
    )
  )

  item_cols <- setdiff(names(X), id_col)
  all_columns_all_na_input <- all(vapply(
    item_cols,
    function(col) all(is.na(X[[col]])),
    logical(1)
  ))

  before_na <- lapply(item_cols, function(col) is.na(X[[col]]))
  X[, (item_cols) := lapply(.SD, function(v) as.numeric(v)), .SDcols = item_cols]
  after_na <- lapply(item_cols, function(col) is.na(X[[col]]))
  new_na_counts <- vapply(
    seq_along(item_cols),
    function(i) sum(!before_na[[i]] & after_na[[i]]),
    numeric(1)
  )
  if (!all_columns_all_na_input && any(new_na_counts > 0)) {
    warn_items <- sprintf("%s (%d)", item_cols[new_na_counts > 0], new_na_counts[new_na_counts > 0])
    warning("SF12 items coerced to NA: ", paste(warn_items, collapse = ", "))
  }

  bounds <- list(
    I1 = c(1, 5),
    I2A = c(1, 3),
    I2B = c(1, 3),
    I3A = c(1, 5),
    I3B = c(1, 5),
    I4A = c(1, 5),
    I4B = c(1, 5),
    I5 = c(1, 5),
    I6A = c(1, 5),
    I6B = c(1, 5),
    I6C = c(1, 5),
    I7 = c(1, 5)
  )
  validate_sf12_items(
    X,
    item_cols,
    bounds,
    suppress_warnings = all_columns_all_na_input
  )

  X <- X[, `:=`(
    I1r = fcase(
      I1 == 1,
      5,
      I1 == 2,
      4.4,
      I1 == 3,
      3.4,
      I1 == 4,
      2,
      I1 == 5,
      1,
      default = NA_real_
    ),
    I5r = 6 - I5,
    I6Ar = 6 - I6A,
    I6Br = 6 - I6B
  )]

  X <- X[, `:=`(
    PF = I2A + I2B,
    RP = I3A + I3B,
    BP = I5r,
    GH = I1r,
    VT = I6Br,
    SF = I7,
    RE = I4A + I4B,
    MH = I6Ar + I6C
  )]

  X[, PF := 100 * (PF - 2) / 4]
  X[,
    c("RP", "RE", "MH") := lapply(.SD, function(v) 100 * (v - 2) / 8),
    .SDcols = c("RP", "RE", "MH")
  ]
  X[,
    c("BP", "GH", "VT", "SF") := lapply(.SD, function(v) 100 * (v - 1) / 4),
    .SDcols = c("BP", "GH", "VT", "SF")
  ]

  X <- X[, `:=`(
    PF_Z = (PF - 81.18122) / 29.10588,
    RP_Z = (RP - 80.52856) / 27.13526,
    BP_Z = (BP - 81.74015) / 24.53019,
    GH_Z = (GH - 72.19795) / 23.19041,
    VT_Z = (VT - 55.59090) / 24.84380,
    SF_Z = (SF - 83.73973) / 24.75775,
    RE_Z = (RE - 86.41051) / 22.35543,
    MH_Z = (MH - 70.18217) / 20.50597
  )]

  X <- X[, `:=`(
    PCS = PF_Z *
      0.42402 +
      RP_Z * 0.35119 +
      BP_Z * 0.31754 +
      GH_Z * 0.24954 +
      VT_Z * 0.02877 +
      SF_Z * -0.00753 +
      RE_Z * -0.19206 +
      MH_Z * -0.22069,
    MCS = PF_Z *
      -0.22999 +
      RP_Z * -0.12329 +
      BP_Z * -0.09731 +
      GH_Z * -0.01571 +
      VT_Z * 0.23534 +
      SF_Z * 0.26876 +
      RE_Z * 0.43407 +
      MH_Z * 0.48581
  )]

  X <- X[, `:=`(PCS = 50 + (PCS * 10), MCS = 50 + (MCS * 10))]

  X <- X[, c(id_col, "PCS", "MCS"), with = FALSE]

  newcols <- c(
    id_col,
    paste(visit, "PCS", sep = "_"),
    paste(visit, "MCS", sep = "_")
  )

  setnames(
    X,
    c(id_col, "PCS", "MCS"),
    newcols
  )
  pcs_col <- paste(visit, "PCS", sep = "_")
  mcs_col <- paste(visit, "MCS", sep = "_")
  idx <- match(df[[id_col]], X[[id_col]])
  df[, (pcs_col) := X[[pcs_col]][idx]]
  df[, (mcs_col) := X[[mcs_col]][idx]]

  df[, ..newcols]
}
