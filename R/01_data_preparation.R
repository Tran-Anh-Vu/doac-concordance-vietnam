required_input_columns <- function() {
  c(
    "study_record_id", "age_years", "sex_code", "weight_kg", "height_cm", "bmi_source",
    "v112_dh_creatinin_mcmol_l", "creatinine_discharge_umol_l",
    "anticoagulant_drug_source_recorded", "anticoagulant_dose_source_recorded",
    "anticoagulant_doses_per_day", "anticoagulant_drug_discharge_final",
    "anticoagulant_dose_discharge", "anticoagulant_doses_per_day_discharge",
    "paired_doac_cohort_flag", "doac_discharge_strategy", "admission_prescription_source",
    "v090_cl_thoi_gian_nam_vien_ngay", "hemoglobin_g_per_l", "pulse_bpm",
    "systolic_bp_mmhg", "af_type", "v080_cb_muc_o_trieu_chung_rung_nhi",
    "v022_v_suy_tim", "v021_u_tang_huyet_ap", "v023_w_benh_m_vanh", "v024_x_benh_m_ngoai_vi",
    "v039_am_ai_thao_uong", "v025_y_ot_quy_nao_tia", "v026_z_tien_su_tac_mach",
    "v027_aa_tien_su_xuat_huyet", "v045_as_benh_than_man", "v036_aj_roi_loan_mo_mau",
    "v044_ar_benh_phoi_man_tinh_hen_copd_gian_phe_quan", "v042_ap_cuong_giap",
    "v043_aq_suy_giap", "v105_da_so_luong_tieu_cau_g_l", "v145_eo_uong_kinh_nhi_trai",
    "lvef_percent", "cha2ds2_va_recalculated", "v065_bm_suy_than_cap"
  )
}

prepare_data <- function(path) {
  if (!file.exists(path)) stop("Confidential input not found: ", path)
  d <- read.csv(path, check.names = FALSE, stringsAsFactors = FALSE, na.strings = c("", "NA"), fileEncoding = "UTF-8-BOM",
    colClasses = c(study_record_id = "character"))
  missing <- setdiff(required_input_columns(), names(d))
  if (length(missing)) stop("Missing required columns: ", paste(missing, collapse = ", "))
  numeric_fields <- setdiff(required_input_columns(), c(
    "study_record_id",
    "anticoagulant_drug_source_recorded", "anticoagulant_drug_discharge_final",
    "doac_discharge_strategy", "admission_prescription_source", "af_type"
  ))
  for (v in numeric_fields) d[[v]] <- as.numeric(d[[v]])
  complete_required <- setdiff(required_input_columns(), c(
    "anticoagulant_drug_discharge_final", "anticoagulant_dose_discharge", "anticoagulant_doses_per_day_discharge"
  ))
  if (anyNA(d[complete_required])) stop("Missing analysis input; verify the source records before analysis.")
  if (any(!vapply(d[intersect(numeric_fields, complete_required)], function(x) all(is.finite(x)), logical(1)))) {
    stop("Non-finite analysis input.")
  }
  stopifnot(
    nrow(d) == 226L, !anyDuplicated(d$study_record_id), !anyNA(d$study_record_id),
    all(nzchar(d$study_record_id)), all(d$age_years >= 80),
    all(d$sex_code %in% c(1, 2)), all(d$weight_kg > 0),
    all(d$v112_dh_creatinin_mcmol_l > 0), all(d$creatinine_discharge_umol_l > 0)
  )
  binary_fields <- c(
    "v022_v_suy_tim", "v021_u_tang_huyet_ap", "v023_w_benh_m_vanh", "v024_x_benh_m_ngoai_vi",
    "v039_am_ai_thao_uong", "v025_y_ot_quy_nao_tia", "v026_z_tien_su_tac_mach",
    "v027_aa_tien_su_xuat_huyet", "v045_as_benh_than_man", "v036_aj_roi_loan_mo_mau",
    "v044_ar_benh_phoi_man_tinh_hen_copd_gian_phe_quan", "v042_ap_cuong_giap",
    "v043_aq_suy_giap", "v065_bm_suy_than_cap"
  )
  stopifnot(
    all(vapply(d[binary_fields], function(x) all(x %in% c(0, 1)), logical(1))),
    all(d$af_type %in% c("kich_phat", "dai_dang", "dai_dang_keo_dai", "vinh_vien")),
    all(d$v080_cb_muc_o_trieu_chung_rung_nhi %in% 1:5),
    all(d$bmi_source > 0), all(d$height_cm > 0), all(d$age_years < 140),
    all(d$anticoagulant_drug_source_recorded %in% agents)
  )
  d$female <- d$sex_code == 2
  cg <- function(scr) (140 - d$age_years) * d$weight_kg / (72 * (scr / 88.4)) * ifelse(d$female, .85, 1)
  d$crcl_admission <- cg(d$v112_dh_creatinin_mcmol_l)
  d$crcl_discharge <- cg(d$creatinine_discharge_umol_l)
  for (pair in list(c("crcl_cg_admission_ml_min", "crcl_admission"), c("crcl_cg_discharge_ml_min", "crcl_discharge"))) {
    if (pair[1] %in% names(d) && any(abs(d[[pair[1]]] - d[[pair[2]]]) > 1e-7, na.rm = TRUE)) {
      stop("Recalculated CrCl differs from locked input: ", pair[1])
    }
  }
  d$crcl_category_admission <- crcl_category(d$crcl_admission)
  d$crcl_category_discharge <- crcl_category(d$crcl_discharge)
  d$bsa_m2 <- sqrt(d$height_cm * d$weight_kg / 3600)
  ckdepi <- function(scr) {
    k <- ifelse(d$female, .7, .9)
    alpha <- ifelse(d$female, -.241, -.302)
    ratio <- (scr / 88.4) / k
    142 * pmin(ratio, 1)^alpha * pmax(ratio, 1)^(-1.2) * .9938^d$age_years * ifelse(d$female, 1.012, 1)
  }
  d$egfr_indexed_admission <- ckdepi(d$v112_dh_creatinin_mcmol_l)
  d$egfr_indexed_discharge <- ckdepi(d$creatinine_discharge_umol_l)
  d$egfr_absolute_admission <- d$egfr_indexed_admission * d$bsa_m2 / 1.73
  d$egfr_absolute_discharge <- d$egfr_indexed_discharge * d$bsa_m2 / 1.73
  d$weight_le_60 <- d$weight_kg <= 60
  d$anaemia <- d$hemoglobin_g_per_l < ifelse(d$female, 120, 130)
  d$vascular_disease <- d$v023_w_benh_m_vanh == 1 | d$v024_x_benh_m_ngoai_vi == 1
  d$stroke_tia_embolism <- d$v025_y_ot_quy_nao_tia == 1 | d$v026_z_tien_su_tac_mach == 1
  d$thyroid_disease <- d$v042_ap_cuong_giap == 1 | d$v043_aq_suy_giap == 1
  source_map <- c(
    "Đơn BV Bạch Mai" = "Study-centre prescription",
    "Đơn tuyến dưới" = "External-facility prescription", "Đơn nhớ lại" = "Recall-based medication history"
  )
  d$admission_source <- unname(source_map[d$admission_prescription_source])
  if (anyNA(d$admission_source)) stop("Unrecognised admission prescription source label.")
  d$paired <- d$paired_doac_cohort_flag == 1
  stopifnot(
    all(d$paired_doac_cohort_flag %in% c(0, 1)),
    all(d$doac_discharge_strategy %in% c("continued_same_doac", "switched_to_other_doac", "switched_to_vka", "stopped_doac_at_discharge")),
    all(d$paired == (d$doac_discharge_strategy %in% c("continued_same_doac", "switched_to_other_doac")))
  )
  p <- d[d$paired, ]
  stopifnot(
    all(p$anticoagulant_drug_discharge_final %in% agents),
    all(is.finite(p$anticoagulant_dose_discharge) & p$anticoagulant_dose_discharge > 0),
    all(is.finite(p$anticoagulant_doses_per_day_discharge) & p$anticoagulant_doses_per_day_discharge > 0),
    all((p$anticoagulant_drug_source_recorded != p$anticoagulant_drug_discharge_final) ==
      (p$doac_discharge_strategy == "switched_to_other_doac"))
  )
  d$discharge_strategy <- ifelse(d$paired, "Continued DOAC",
    ifelse(d$doac_discharge_strategy == "switched_to_vka", "Switched to VKA", "No OAC documented")
  )
  stopifnot(
    sum(d$paired) == 219, sum(d$discharge_strategy == "Switched to VKA") == 2,
    sum(d$discharge_strategy == "No OAC documented") == 5
  )
  d
}
