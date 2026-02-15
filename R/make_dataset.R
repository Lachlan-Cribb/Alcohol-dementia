make_dataset <- function() {
  ### General demographics

  demo <- fread(file.path(data_dir, "SectionA1_GenDemo_XT06_v1.csv"))

  # living status
  prefices <- c("BL_", paste0("AV", 1:10, "_"))

  demo[,
    paste0(prefices, "Live_Alone") := lapply(.SD, \(.x) fifelse(.x == 1, 1, 0)),
    .SDcols = paste0(prefices, "Live")
  ]

  demo[,
    paste0(prefices, "Live_Others") := lapply(.SD, \(.x) {
      fifelse(.x == 2, 1, 0)
    }),
    .SDcols = paste0(prefices, "Live")
  ]

  # with other demos

  demo <- demo[,
    .SD,
    .SDcols = patterns(
      "shared_monash_id|Live_Alone|Live_Others|AgeAtRand|Gender|Country|Ethnicity|Racial|Edu"
    )
  ]

  # Collapse racial categories

  demo[, Racial := fifelse(demo$Racial == 1, 0, 1)]

  ## SES

  ses <- fread(file.path(data_dir, "SectionI1_DerivedBaselineVariables_XT06_v1.csv"))
  ses <- ses[, list(shared_monash_id, Pt_decileIRSAD_aus, Pt_rurality_aus)]

  ### Alcohol and smoking

  alc <- fread(file.path(data_dir, "SectionA2_AlcSmHis_XT06_v1.csv"))

  alc <- alc[,
    .SD,
    .SDcols = patterns(
      "shared_monash_id|SmkStatus$|BL_Alc$|BL_SmHis|AlcDrinker|AlcDays|AlcNo|AlcWknd"
    )
  ][, .SD, .SDcols = !patterns("^C_|^AV11|^AV12|^AV13")]

  alc[, BL_SmHisCurrent := fifelse(BL_SmHis == 1, 1, 0)]
  alc[, BL_SmHisFormer := fifelse(BL_SmHis == 2, 1, 0)]

  ### Medical history

  medhist <- fread(file.path(data_dir, "SectionB1_MedicalHistory_XT06_v1.csv"))

  medhist <- medhist[, list(shared_monash_id, Pt_Cr, DAB)]
  medhist[, `:=`(
    Pt_Cr = fifelse(Pt_Cr == -1, NA_integer_, Pt_Cr),
    DAB = fifelse(DAB == -1, NA_integer_, DAB)
  )]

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

  ### Physical function

  physfun <- fread(file.path(data_dir, "SectionD1_PhysFunction_XT06_v1.csv"))

  ### CESD ###

  cesd <- fread(file.path(data_dir, "SectionE2_CESD_XT06_v1.csv"))

  cesd <- cesd[,
    .SD,
    .SDcols = patterns("shared_monash_id|^BL_CesdOverall|^AV.*_CesdOverall")
  ][, .SD, .SDcols = !patterns("AV11|AV12|AV13|Reassess")]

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

  ### Derived variables - TO DO - IRSAD ###

  ### Merge data ###

  joined <- list(
    demo,
    ses,
    alc,
    medhist,
    phys,
    screen,
    ms,
    cog,
    cesd,
    visits,
    outcomes,
    cvd,
    frailty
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
