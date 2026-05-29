make_dataset <- function() {
  ### General demographics

  demo <- fread(file.path(data_dir, "SectionA1_GenDemo_XT06_v1.csv"))

  # living status
  prefices <- c("BL_", paste0("AV", 1:10, "_"))

  demo[,
    paste0(prefices, "Live_Alone") := lapply(.SD, \(.x) fifelse(.x == 1, 1, 0)),
    .SDcols = paste0(prefices, "Live")
  ]

  # with other demos

  demo <- demo[,
    .SD,
    .SDcols = patterns(
      "shared_monash_id|Live_Alone|AgeAtRand|Gender|Country|Ethnicity|Racial|Edu"
    )
  ]

  # Collapse racial categories

  demo[, Racial := fifelse(Racial == 1, 0, 1)]

  ## SES

  ses <- fread(file.path(data_dir, "SectionI1_DerivedBaselineVariables_XT06_v1.csv"))
  ses <- ses[, list(shared_monash_id, Pt_decileIRSAD_aus, Pt_rurality_aus)]
  ses2 <- fread(file.path(data_dir, "SectionI3_LongitudinalDerivedVariables_XT06_v1.csv"))
  ses2 <- ses2[, list(shared_monash_id, Pt_SDI_usa)]
  ses <- merge(ses, ses2, by = "shared_monash_id")

  # combine Australian and US SES scores
  ses[, Pt_SDI_usa := -1 * Pt_SDI_usa] # reverse so higher --> higher SES
  # standardise so on common scale
  ses[, Pt_decileIRSAD_aus := scale(Pt_decileIRSAD_aus)[, 1]]
  ses[, Pt_SDI_usa := scale(Pt_SDI_usa)[, 1]]
  ses[, BL_SES := fifelse(!is.na(Pt_decileIRSAD_aus), Pt_decileIRSAD_aus, Pt_SDI_usa)]
  ses <- ses[, list(shared_monash_id, BL_SES)]

  ### Alcohol and smoking

  alc <- fread(file.path(data_dir, "SectionA2_AlcSmHis_XT06_v1.csv"))

  alc <- alc[,
    .SD,
    .SDcols = patterns(
      "shared_monash_id|SmkStatus$|BL_Alc$|BL_SmHis|AlcDrinker|AlcDays|AlcNo|AlcWknd"
    )
  ][, .SD, .SDcols = !patterns("^C_|^AV11|^AV12|^AV13")]

  # set alcohol quantity and frequency to zero for people who do not drink
  alc[
    (is.na(BL_AlcNo) | is.na(BL_AlcDays)) & BL_Alc %in% c(2, 3),
    c("BL_AlcNo", "BL_AlcDays") := .(0, 0)
  ]

  for (k in paste0("AV", 1:10)) {
    drinker_var <- paste0(k, "_AlcDrinker")
    quantity_var <- paste0(k, "_AlcNo")
    freq_var <- paste0(k, "_AlcDays")

    alc[
      (is.na(get(quantity_var)) | is.na(get(freq_var))) & get(drinker_var) == 0,
      c(quantity_var, freq_var) := .(0, 0)
    ]
  }

  # smoking

  alc[, BL_SmHisCurrent := fifelse(BL_SmHis == 1, 1, 0)]
  alc[, BL_SmHisFormer := fifelse(BL_SmHis == 2, 1, 0)]

  ### Medical history

  medhist <- fread(file.path(data_dir, "SectionB1_MedicalHistory_XT06_v1.csv"))

  medhist <- medhist[, list(shared_monash_id, Pt_Cr)]
  medhist[, `:=`(Pt_Cr = fifelse(Pt_Cr == -1, NA_integer_, Pt_Cr))]

  ## Parental dementia

  fam_hist <- fread(file.path(data_dir, "SectionB6_FamilyMedicalHistory_XT06_v1.csv"))

  fam_hist[,
    BL_Parent_Dementia := fcase(
      BL_FA_Dementia > 0 | BL_MO_Dementia > 0,
      1L,
      is.na(BL_FA_Dementia) & is.na(BL_MO_Dementia),
      NA_integer_,
      default = 0L
    )
  ]

  fam_hist <- fam_hist[, list(shared_monash_id, BL_Parent_Dementia)]

  ### Physical exams

  phys <- fread(file.path(data_dir, "SectionB2_PhysicalExam_XT06_v1.csv"))

  phys <- phys[, .SD, .SDcols = patterns("shared_monash_id|SBP_Mean|_BMI")][,
    .SD,
    .SDcols = !patterns("^C_|^AV11|^AV12|^AV13")
  ]

  ### Cancer screening (negative treatment control)

  screen <- fread(file.path(data_dir, "SectionB3_CancerScreening_XT06_v1.csv"))

  screen <- screen[, list(shared_monash_id, AV1_Skn_Phy)]

  ### MMSE ###

  ms <- fread(file.path(data_dir, "SectionC1_3MS_XT06_v2.csv"))

  # transform phone MMSE to be on same scale with regular MMSE

  ms_transformed <-
    lapply(
      c("BL", paste0("AV", 1:11)),
      transform_ms,
      data = ms
    ) |>
    as.data.table() |>
    setnames(paste0(c("BL", paste0("AV", 1:11)), "_MMSE"))

  ms <- cbind(ms, ms_transformed)

  ms <- ms[, .SD, .SDcols = patterns("shared_monash_id|^BL_MMSE$|^AV.*_MMSE$")]

  ### Other cognitive outcomes ###

  cog <- fread(file.path(data_dir, "SectionC2_OtherCogs_XT06_v2.csv"))

  cog <- cog[,
    .SD,
    .SDcols = patterns(
      "shared_monash_id|^BL_HVLT4|^AV.*_HVLT4$|^BL_COWAT|^AV.*_COWAT$|^BL_SDMT|^AV.*_SDMT$"
    )
  ][, .SD, .SDcols = !patterns("AV12|AV13")]

  ### CESD ###

  cesd <- fread(file.path(data_dir, "SectionE2_CESD_XT06_v1.csv"))

  cesd <- cesd[,
    .SD,
    .SDcols = patterns("shared_monash_id|^BL_CesdOverall|^AV.*_CesdOverall")
  ][, .SD, .SDcols = !patterns("AV11|AV12|AV13|Reassess")]

  ### SF-12 ###

  sf <- fread(file.path(data_dir, "SectionE3_SF12_XT06_v1.csv"))

  sf <- sf[, .SD, .SDcols = !patterns("^C_")]
  visit_vars <- c("BL", paste0("AV", 1:10))

  # calculate SF-12 summary scores (see R/sf12.R)
  sf_scores <- lapply(visit_vars, \(visit) sf12(visit, sf))

  scores_dt <- Reduce(
    function(x, y) {
      merge(
        x,
        y,
        by = "shared_monash_id",
        all = TRUE
      )
    },
    sf_scores
  )

  ### LIFE questionnaire score ###

  life <- fread(file.path(data_dir, "SectionE1_LIFE_XT06_v1.csv"))

  life_vars <- c(
    "Housework",
    "WalkBlocks",
    "Lifting",
    "PrepMeals",
    "CommunityAct",
    "Walk1Block",
    "Lift10pounds",
    "MngMoney",
    "Gripping",
    "Telephone",
    "GetInCar",
    "FamilyCare",
    "RaiseArms",
    "Errands",
    "ClimbStairs"
  )

  for (t in 0:10) {
    visit <- if (t == 0) "BL" else paste0("AV", t)
    vars <- paste0(visit, "_", life_vars)

    life[, (vars) := lapply(.SD, function(x) ifelse(x %in% c(-1, 6), NA, x)), .SDcols = vars]

    score_col <- paste0(visit, "_life_score")

    life[,
      (score_col) := {
        all_na <- rowSums(is.na(.SD)) == length(vars)
        out <- rowMeans(.SD, na.rm = TRUE)
        out[all_na] <- NA_real_
        out
      },
      .SDcols = vars
    ]
  }

  life <- life[, .SD, .SDcols = patterns("shared_monash_id|life_score")]

  ### Visits ###

  visits <- fread(file.path(data_dir, "SectionH1_Visits_XT06_v1.csv"))

  visits <- visits[,
    .SD,
    .SDcols = patterns(
      "shared_monash_id|^AV.*_DSR$|^AV.*_Conduct$|^AV.*_Possible$"
    )
  ][, .SD, .SDcols = !patterns("AV13|Reassess|Path")]

  ### Outcomes ###

  outcomes <- fread(file.path(
    data_dir,
    "SectionF3_SecondaryEndpoints_XT06_v2.csv"
  ))

  outcomes <- outcomes[, list(
    shared_monash_id,
    Death,
    Death_DSR,
    Dementia,
    Dementia_DSR,
    Cancer,
    Cancer_DSR
  )]

  ### CVD ###

  cvd <- fread(file.path(data_dir, "SectionF5_DerivedEndpoints_XT06_v2.csv"))

  cvd <- cvd[, list(shared_monash_id, CVD_protocol, CVD_protocol_DSR)]

  ### Frailty ###

  frailty <- read_stata(file.path(
    data_dir,
    "../For_Lachlan/3. Final_Aung_Edited_FI_FrailtyVariables_Only_Longitudinal_XT06_v2_Feb_2026.dta"
  ))

  setDT(frailty)

  setnames(frailty, "Safehaven", "shared_monash_id")

  frailty <- frailty[, .SD, .SDcols = patterns("shared_monash_id|_DAI50$")]
  frailty <- frailty[, .SD, .SDcols = !patterns("^AV12|^AV13")]

  ### Polypharmacy ###
  meds <- fread(file.path(data_dir, "SectionB5_ConMeds_XT06_v2.csv"))

  # For participants not reporting any meds (and so missing from data), set their
  #MedPres/MedOn to zero, until they do not attend an annual visit, then they get NA
  meds <- merge(meds, visits[, list(shared_monash_id)], by = "shared_monash_id", all = TRUE)
  meds <- merge(meds, visits, by = "shared_monash_id", all.x = TRUE)
  meds[, ATC := fifelse(is.na(ATC), "None", ATC)]
  meds[, Baseline_MedPres := fifelse(ATC == "None", 0, Baseline_MedPres)]
  for (t in 1:10) {
    meds[
      ATC == "None",
      (paste0("AV", t, "_MedPres")) := fcase(
        !is.na(get(paste0("AV", t, "_Conduct"))) &
          get(paste0("AV", t, "_Conduct")) != 2,
        0,
        is.na(get(paste0("AV", t, "_Conduct"))) |
          get(paste0("AV", t, "_Conduct")) == 2,
        NA_real_
      )
    ]
  }

  # columns indicating a med is active at each visit
  visit_med_cols <- list(
    BL = "Baseline_MedPres",
    AV1 = c("BL_MedPres", "AV1_MedPres", "AV1_MedOn"),
    AV2 = c("AV2_MedPres", "AV2_MedOn"),
    AV3 = c("AV3_MedPres", "AV3_MedOn"),
    AV4 = c("AV4_MedPres", "AV4_MedOn"),
    AV5 = c("AV5_MedPres", "AV5_MedOn"),
    AV6 = c("AV6_MedPres", "AV6_MedOn"),
    AV7 = c("AV7_MedPres", "AV7_MedOn"),
    AV8 = "AV8_MedOn",
    AV9 = "AV9_MedOn",
    AV10 = "AV10_MedOn"
  )

  # count meds per person per visit (one row per ATC code, so .N = total meds)
  polypharm <- lapply(names(visit_med_cols), function(visit) {
    cols <- visit_med_cols[[visit]]
    col_data <- meds[, .SD, .SDcols = cols]
    col_name <- paste0(visit, "_NMeds")

    # observed: participant has at least one non-NA value in visit cols
    observed <- unique(meds[
      Reduce(`|`, lapply(col_data, Negate(is.na))),
      .(shared_monash_id)
    ])

    # active: at least one visit col == 1
    counts <- meds[
      Reduce(`|`, lapply(col_data, `==`, 1))
    ][, .N, by = shared_monash_id] |>
      setnames("N", col_name)

    # observed with no active meds -> 0; unobserved -> NA
    merge(observed, counts, by = "shared_monash_id", all.x = TRUE)[
      is.na(get(col_name)),
      (col_name) := 0L
    ]
  })

  polypharm <- Reduce(
    function(x, y) merge(x, y, by = "shared_monash_id", all = TRUE),
    polypharm
  )

  ### Diabetes ###

  ##  Diabetes medication
  diab_meds <- meds[grepl("^A10", ATC)]

  diab_med <- lapply(names(visit_med_cols), function(visit) {
    cols <- visit_med_cols[[visit]]
    col_name <- paste0(visit, "_DiabMed")

    # observed: any participant with med data at this visit (full meds, not just A10)
    observed <- unique(meds[
      Reduce(`|`, lapply(meds[, .SD, .SDcols = cols], Negate(is.na))),
      .(shared_monash_id)
    ])

    # active: had at least one A10 med at this visit
    active <- unique(diab_meds[
      Reduce(`|`, lapply(diab_meds[, .SD, .SDcols = cols], `==`, 1)),
      .(shared_monash_id)
    ])[, (col_name) := 1L]

    # observed without A10 med -> 0; not observed -> NA
    merge(observed, active, by = "shared_monash_id", all.x = TRUE)[
      is.na(get(col_name)),
      (col_name) := 0L
    ]
  })

  diab_med <- Reduce(
    function(x, y) merge(x, y, by = "shared_monash_id", all = TRUE),
    diab_med
  )

  ## Elevated glucose
  path <- fread(file.path(data_dir, "SectionB4_LongitudinalPathology_XT06_v2.csv"))
  path <- path[, .SD, .SDcols = patterns("shared_monash_id|BL_Glc_mmolL|^AV(10|[1-9])_Glc_mmolL$")]
  glc_cols <- names(path)[-1]
  elev_glc_cols <- sub("Glc_mmolL", "Elev_Glucose", glc_cols)
  path[,
    (elev_glc_cols) := lapply(.SD, \(x) fifelse(x >= 7, 1L, 0L, na = NA_integer_)),
    .SDcols = glc_cols
  ]

  diab <- merge(diab_med, path, by = "shared_monash_id", all = TRUE)
  diab[,
    BL_Diabetes := fcase(
      BL_DiabMed == 1 | BL_Elev_Glucose == 1,
      1L,
      is.na(BL_DiabMed) & is.na(BL_Elev_Glucose),
      NA_integer_,
      default = 0L
    )
  ]

  ## Elevated glucose or diabetes medication

  for (t in 1:10) {
    if (t == 1) {
      prev_diab <- "BL_Diabetes"
    } else {
      prev_diab <- paste0("AV", t - 1, "_Diabetes")
    }
    med <- paste0("AV", t, "_DiabMed")
    glc <- paste0("AV", t, "_Elev_Glucose")
    diab[,
      paste0("AV", t, "_Diabetes") := fcase(
        get(med) == 1 | get(glc) == 1,
        1L,
        get(med) == 0 & get(glc) == 0,
        0L,
        default = get(prev_diab)
      )
    ]
  }

  diab <- diab[, .SD, .SDcols = patterns("shared_monash_id|_Glc_mmolL$|_DiabMed$|_Diabetes$")]

  ### eGFR and LDL ###
  path <- fread(file.path(data_dir, "SectionB4_LongitudinalPathology_XT06_v2.csv"))
  path <- path[, .SD, .SDcols = patterns("shared_monash_id|eGFR_CKD|LDL_mmolL")]
  path <- path[, .SD, .SDcols = !patterns("^C_|^AV11_|^AV12_|^AV13_|^CO_")]

  ### Merge data ###

  joined <- list(
    demo,
    ses,
    alc,
    medhist,
    phys,
    scores_dt,
    life,
    screen,
    ms,
    cog,
    cesd,
    visits,
    outcomes,
    cvd,
    frailty,
    polypharm,
    fam_hist,
    diab,
    path
  )

  joined <- Reduce(
    function(x, y) {
      merge(x, y, by = "shared_monash_id", all = TRUE)
    },
    joined
  )

  ## remove commentary code variables
  joined[, .SD, .SDcols = !patterns("^C_")]
}
