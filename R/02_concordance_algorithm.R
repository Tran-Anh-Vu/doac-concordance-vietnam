# Appendix A: unrounded CrCl.
classify_regimen <- function(drug, dose, frequency, age, weight, scr_umol, renal, standard = "ESC_EHRA") {
  n <- length(drug)
  out <- rep(NA_character_, n)
  stopifnot(n > 0, all(vapply(list(dose, frequency, age, weight, scr_umol, renal), length, integer(1)) == n))
  drug <- tolower(drug)
  dose <- as.numeric(dose)
  frequency <- as.numeric(frequency)
  if (any(!drug %in% agents)) stop("Unknown DOAC agent.")
  if (any(!is.finite(c(dose, frequency, age, weight, scr_umol, renal)))) stop("Invalid classification input.")
  if (any(dose <= 0 | frequency <= 0)) stop("Non-positive dose/frequency.")
  if (standard == "ESC_EHRA") {
    invalid <- (drug == "dabigatran" & renal < 30) | (drug != "dabigatran" & renal < 15)
    api_reduce <- ((age >= 80) + (weight <= 60) + (scr_umol >= 133) >= 2) | renal < 30
    dab_dose <- rep(110, n)
    edo_reduce <- renal <= 50 | weight <= 60
    riv_reduce <- renal < 50
  } else if (standard == "ACC_AHA_2023") {
    # ACC/AHA Table 19: no automatic CrCl <15 exclusion for apixaban or rivaroxaban.
    invalid <- (drug == "dabigatran" & renal < 15) | (drug == "edoxaban" & (renal < 15 | renal > 95))
    api_reduce <- (age >= 80) + (weight <= 60) + (scr_umol >= 133) >= 2
    dab_dose <- ifelse(renal <= 30, 75, 150)
    edo_reduce <- renal <= 50
    riv_reduce <- renal <= 50
  } else {
    stop("Unknown operational standard.")
  }
  expected <- ifelse(drug == "apixaban", ifelse(api_reduce, 2.5, 5),
    ifelse(drug == "dabigatran", dab_dose,
      ifelse(drug == "edoxaban", ifelse(edo_reduce, 30, 60), ifelse(riv_reduce, 15, 20))
    )
  )
  expected_frequency <- ifelse(drug %in% c("apixaban", "dabigatran"), 2, 1)
  out[invalid] <- "renal_threshold"
  exact <- !invalid & abs(dose - expected) < 1e-8 & frequency == expected_frequency
  out[exact] <- "concordant"
  lower <- dose * frequency < expected * expected_frequency
  higher <- dose * frequency > expected * expected_frequency
  out[!invalid & !exact & lower] <- "underdosing"
  out[!invalid & !exact & higher] <- "overdosing"
  if (anyNA(out)) stop("Equal daily dose with discordant components: requires adjudication, not automatic concordance.")
  out
}
classify_dataset <- function(d, standard = "ESC_EHRA", renal_method = "CG") {
  standard <- match.arg(standard, c("ESC_EHRA", "ACC_AHA_2023"))
  renal_method <- match.arg(renal_method, c("CG", "CKD_EPI"))
  adm <- if (renal_method == "CG") d$crcl_admission else d$egfr_absolute_admission
  dis <- if (renal_method == "CG") d$crcl_discharge else d$egfr_absolute_discharge
  d$admission_status <- with(d, classify_regimen(
    anticoagulant_drug_source_recorded,
    anticoagulant_dose_source_recorded, anticoagulant_doses_per_day, age_years, weight_kg, v112_dh_creatinin_mcmol_l, adm, standard
  ))
  d$discharge_status <- NA_character_
  p <- d[d$paired, ]
  d$discharge_status[d$paired] <- with(p, classify_regimen(
    anticoagulant_drug_discharge_final,
    anticoagulant_dose_discharge, anticoagulant_doses_per_day_discharge, age_years, weight_kg, creatinine_discharge_umol_l, dis[d$paired], standard
  ))
  d
}
algorithm_self_tests <- function() {
  classify <- function(drug, dose, freq = 1, age = 80, weight = 65, scr = 100, renal = 50, standard = "ESC_EHRA") {
    classify_regimen(drug, dose, freq, age, weight, scr, renal, standard)
  }
  stopifnot(
    classify("rivaroxaban", 20, renal = 50) == "concordant",
    classify("rivaroxaban", 15, renal = 49.999) == "concordant",
    classify("edoxaban", 30, renal = 50) == "concordant",
    classify("edoxaban", 60, renal = 50.001) == "concordant",
    classify("edoxaban", 30, renal = 70, weight = 60) == "concordant",
    classify("apixaban", 2.5, 2, renal = 29.999) == "concordant",
    classify("apixaban", 5, 2, renal = 30) == "concordant",
    classify("apixaban", 2.5, 2, renal = 30, scr = 133) == "concordant",
    classify("apixaban", 5, 2, renal = 14.999) == "renal_threshold",
    classify("dabigatran", 110, 2, renal = 29.999) == "renal_threshold",
    classify("dabigatran", 110, 2, renal = 30) == "concordant",
    classify("dabigatran", 75, 2, renal = 30, standard = "ACC_AHA_2023") == "concordant",
    classify("edoxaban", 60, renal = 95.001, standard = "ACC_AHA_2023") == "renal_threshold",
    classify("apixaban", 2.5, 2, renal = 10, scr = 200, standard = "ACC_AHA_2023") == "concordant"
  )
  mismatch <- try(classify("apixaban", 5, 1, weight = 50, renal = 40), silent = TRUE)
  stopifnot(inherits(mismatch, "try-error"))
  invisible(TRUE)
}
