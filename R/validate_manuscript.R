# Manuscript values for validation only.
validate_manuscript <- function(d, primary, secondary, sensitivity, tables, output_dir) {
  checks <- list()
  check <- function(name, actual, expected, tolerance = 0) {
    passed <- length(actual) == length(expected) && !anyNA(actual) &&
      if (is.numeric(actual) && is.numeric(expected)) all(abs(actual - expected) <= tolerance) else identical(as.character(actual), as.character(expected))
    checks[[length(checks) + 1]] <<- data.frame(
      check = name, actual = paste(actual, collapse = "; "),
      expected = paste(expected, collapse = "; "), passed = passed
    )
  }
  check("Full admission-DOAC cohort", nrow(d), 226)
  check("Paired cohort", sum(d$paired), 219)
  check("Full admission states", as.integer(table(factor(d$admission_status, levels = status_levels))), c(156, 36, 17, 17))
  check("Table 3 all 24 transition cells", as.integer(secondary$transition_matrix), as.integer(matrix(
    c(142, 10, 1, 1, 0, 2, 18, 15, 1, 0, 0, 2, 9, 2, 5, 0, 0, 1, 10, 0, 1, 4, 2, 0), 4, 6,
    byrow = TRUE
  )))
  check("Table 4 all 16 agent cells", as.integer(secondary$agent_matrix), as.integer(matrix(
    c(52, 0, 5, 2, 2, 4, 2, 2, 2, 0, 19, 1, 29, 0, 25, 74), 4, 4,
    byrow = TRUE
  )))
  check("Transition group totals", secondary$transition_proportions$n, c(142, 37, 28, 12))
  p <- secondary$paired
  for (j in seq_along(transition_levels)) {
    x <- p[p$transition == transition_levels[j], ]
    actual <- c(
      sum(x$agent_switch), sum(x$same_agent_adjustment), sum(!x$regimen_changed),
      sum(x$crcl_category_changed), sum(x$crcl_threshold_crossed), sum(x$apixaban_scr_changed),
      as.integer(table(factor(x$combined_pattern, levels = c("Regimen change only", "Patient-criteria change only", "Both changed", "Neither changed"))))
    )
    expected <- list(
      c(43, 1, 98, 27, 13, 0, 37, 6, 7, 92), c(17, 11, 9, 16, 14, 3, 23, 9, 5, 0),
      c(9, 1, 18, 5, 3, 1, 7, 0, 3, 18), c(1, 3, 8, 7, 7, 4, 3, 8, 1, 0)
    )[[j]]
    check(paste("Table S3:", transition_levels[j]), actual, expected)
  }
  check("Regimen-change counts", c(sum(p$agent_switch), sum(p$same_agent_adjustment), sum(!p$regimen_changed)), c(70, 16, 133))
  ct <- tables$Supplementary_Table_S4
  check("Table S4 net changes", ct[["Net change in nonconcordance, n"]], c(-16, -8, -1, -9, -25))
  check("Table S4 contributions", as.numeric(ct[["Contribution to overall paired RD, percentage points"]]), c(-7.31, -3.65, -.46, -4.11, -11.42), .00001)
  check("Table 2 admissions", primary$admission_n, c(154, 65, 34, 16, 15))
  check("Table 2 discharges", primary$discharge_n, c(179, 40, 27, 8, 5))
  check("Table 2 RD (1 dp)", sprintf("%.1f", primary$rd), c("11.4", "-11.4", "-3.2", "-3.7", "-4.6"))
  check("Table 2 CI lower (1 dp)", sprintf("%.1f", primary$lower), c("4.8", "-18.0", "-8.7", "-7.7", "-8.4"))
  check("Table 2 CI upper (1 dp)", sprintf("%.1f", primary$upper), c("18.0", "-4.8", "2.3", "0.1", "-1.1"))
  check("Table 2 p values", fmt_p(primary$p_value), c("<0.001", "<0.001", "0.281", "0.057", "0.006"))
  s <- sensitivity$results
  check("Table 7 denominators", s$n, c(219, 217, 165, 149, 207, 164, 219, 219, 213))
  check("Table 7 admissions", s$admission_n, c(65, 63, 50, 39, 54, 44, 63, 85, 63))
  check("Table 7 discharges", s$discharge_n, c(40, 40, 33, 30, 34, 28, 43, 62, 39))
  check("Table 7 RD", sprintf("%.1f", s$rd), c("-11.4", "-10.6", "-10.3", "-6.0", "-9.7", "-9.8", "-9.1", "-10.5", "-11.3"))
  check("Table 7 lower CI", sprintf("%.1f", s$lower), c("-18.0", "-17.1", "-18.0", "-14.1", "-16.2", "-16.5", "-15.6", "-17.8", "-18.0"))
  check("Table 7 upper CI", sprintf("%.1f", s$upper), c("-4.8", "-4.0", "-2.5", "2.0", "-3.1", "-3.1", "-2.6", "-3.1", "-4.5"))
  check("Table 7 p values", fmt_p(s$p_value), c("<0.001", "0.001", "0.008", "0.150", "0.003", "0.002", "0.005", "0.004", "<0.001"))
  reclass <- list(
    matrix(c(147, 7, 0, 0, 0, 34, 0, 0, 0, 0, 16, 0, 9, 2, 3, 1), 4, byrow = TRUE),
    matrix(c(172, 7, 0, 0, 0, 27, 0, 0, 0, 0, 8, 0, 4, 0, 0, 1), 4, byrow = TRUE),
    matrix(c(114, 40, 0, 0, 0, 34, 0, 0, 9, 0, 7, 0, 11, 1, 0, 3), 4, byrow = TRUE),
    matrix(c(150, 29, 0, 0, 0, 27, 0, 0, 4, 0, 4, 0, 3, 0, 0, 2), 4, byrow = TRUE)
  )
  for (i in 1:4) check(paste("Table S5 block", i, "all matrix cells"), as.numeric(as.matrix(sensitivity$reclassification[[i]][1:4, 2:5])), as.numeric(reclass[[i]]))
  smd_expected <- c(
    "Age, years*" = .007, "Sex†" = .060, "Body weight, kg*" = .287, "Body weight <=60 kg†" = .333,
    "Body mass index, kg/m2*" = .260, "Heart rate, beats/min*" = .163, "Systolic blood pressure, mm Hg*" = .268,
    "Serum creatinine, µmol/L*" = .340, "CrCl, mL/min*" = .096, "CrCl category, mL/min‡" = 1.031,
    "Atrial fibrillation type‡" = .284, "EHRA symptom class‡" = .293, "Heart failure†" = .245, "Hypertension†" = .009,
    "Coronary or peripheral vascular disease†" = .058, "Diabetes mellitus†" = .173,
    "History of stroke/TIA/systemic embolism†" = .121, "History of bleeding†" = .111, "Chronic kidney disease†" = .396,
    "Dyslipidaemia†" = .011, "Chronic pulmonary disease†" = .009, "Thyroid disease†" = .018,
    "Haemoglobin, g/L*" = .047, "Anaemia†" = .018, "Platelet count, x10^9/L*" = .151,
    "Left atrial diameter, mm*" = .146, "LVEF, %*" = .359, "CHA2DS2-VA score*" = .227,
    "DOAC prescribed at admission‡" = .378, "Source of admission DOAC-regimen information‡" = .376
  )
  base <- tables$Supplementary_Table_S1
  for (label in names(smd_expected)) {
    i <- match(label, base$Characteristic)
    check(paste("Table S1 SMD:", label), as.numeric(base[i, 5]), unname(smd_expected[label]), .000001)
  }
  check("Overall baseline anaemia", sum(d$anaemia), 89)
  check("Admission regimen source counts", as.integer(table(factor(d$admission_source, levels = c("Study-centre prescription", "External-facility prescription", "Recall-based medication history")))), c(79, 141, 6))
  check("LOS full median [Q1,Q3]", fmt_q(d$v090_cl_thoi_gian_nam_vien_ngay), "7.0 [5.0 - 9.0]")
  check("LOS paired median [Q1,Q3]", fmt_q(p$v090_cl_thoi_gian_nam_vien_ngay), "7.0 [5.0 - 9.5]")
  check("Table 6 strategy Fisher exact p", fmt_p(secondary$strategy_p), "0.038")
  check("Table 6 stratum totals", colSums(secondary$strategy_matrix), c(6, 79, 112, 29))
  check("Table 6 strategy cells", as.integer(secondary$strategy_matrix), as.integer(matrix(c(5, 74, 111, 29, 1, 1, 0, 0, 0, 4, 1, 0), 3, 4, byrow = TRUE)))
  renal_status <- table(factor(p$discharge_status, levels = status_levels), p$crcl_category_discharge)
  check("Table 6 concordance cells", as.integer(renal_status), as.integer(matrix(c(0, 68, 97, 14, 0, 4, 8, 15, 0, 2, 6, 0, 5, 0, 0, 0), 4, 4, byrow = TRUE)))
  drug_expected <- list(
    apixaban = list(c(47, 7, 0, 5), c(69, 12, 1, 3), c(5, 5, 0, 0)),
    dabigatran = list(c(4, 2, 0, 4), c(4, 0, 0, 0), c(0, 0, 0, 0)),
    edoxaban = list(c(17, 3, 1, 1), c(46, 3, 1, 1), c(4, 3, 0, 0)),
    rivaroxaban = list(c(86, 22, 15, 5), c(60, 12, 6, 1), c(5, 7, 0, 0))
  )
  for (agent in agents) {
    for (k in 1:3) {
      keep <- if (k == 1) p$anticoagulant_drug_source_recorded == agent else p$anticoagulant_drug_discharge_final == agent
      if (k == 3) keep <- keep & p$crcl_discharge >= 50
      state <- if (k == 1) p$admission_status[keep] else p$discharge_status[keep]
      check(
        paste("Table 5", agent, c("admission", "discharge", "discharge CrCl >=50")[k]),
        as.integer(table(factor(state, levels = status_levels))), drug_expected[[agent]][[k]]
      )
    }
  }
  nonpaired <- d[!d$paired, ]
  check("Table S2 VKA age range", range(nonpaired$age_years[nonpaired$discharge_strategy == "Switched to VKA"]), c(80, 83))
  check("Table S2 no OAC age range", range(nonpaired$age_years[nonpaired$discharge_strategy == "No OAC documented"]), c(80, 85))
  check("Nonpaired cases have documented admission prescriptions", sum(nonpaired$admission_source == "Recall-based medication history"), 0)
  check("Transition 4x4 grand total", sum(secondary$transition_matrix[, 1:4]), 219)
  check("Agent 4x4 grand total", sum(secondary$agent_matrix), 219)
  check("Table count", length(tables), 12)
  continuous_targets <- c(
    "Age, years*" = "85.0 [81.0 - 88.0]|85.0 [82.0 - 88.0]|84.0 [81.0 - 89.0]",
    "Body weight, kg*" = "53.4 (10.7)|52.5 (10.2)|55.6 (11.5)",
    "Body mass index, kg/m2*" = "21.5 [19.5 - 23.4]|21.5 [19.2 - 23.3]|21.6 [19.6 - 25.3]",
    "Heart rate, beats/min*" = "87.0 [76.0 - 100.0]|87.5 [78.0 - 102.0]|85.0 [72.0 - 96.0]",
    "Systolic blood pressure, mm Hg*" = "130.0 [119.2 - 150.0]|134.5 [118.8 - 153.2]|130.0 [120.0 - 141.5]",
    "Serum creatinine, µmol/L*" = "98.0 [75.0 - 125.0]|97.0 [74.8 - 120.2]|104.5 [75.0 - 140.5]",
    "CrCl, mL/min*" = "33.9 [25.0 - 44.5]|33.8 [26.0 - 42.2]|34.9 [23.9 - 50.6]",
    "Haemoglobin, g/L*" = "126.0 [113.0 - 140.0]|126.0 [113.0 - 139.5]|126.5 [114.2 - 140.8]",
    "Platelet count, x10^9/L*" = "231.5 [183.2 - 279.0]|233.5 [188.8 - 287.8]|227.0 [175.5 - 271.8]",
    "Left atrial diameter, mm*" = "40.0 [36.0 - 44.0]|40.0 [36.0 - 44.0]|40.0 [36.0 - 44.0]",
    "LVEF, %*" = "59.0 [48.0 - 64.0]|58.0 [45.8 - 64.0]|61.0 [56.0 - 65.0]",
    "CHA2DS2-VA score*" = "4.0 [3.0 - 5.0]|4.0 [3.0 - 5.0]|5.0 [3.0 - 5.8]"
  )
  for (label in names(continuous_targets)) {
    i <- match(label, base$Characteristic)
    check(paste("Table S1 summaries:", label), unlist(base[i, 2:4], use.names = FALSE),
      strsplit(unname(continuous_targets[label]), "|", fixed = TRUE)[[1]])
  }
  binary_targets <- list(
    weight_le_60 = c(177, 129, 48), v022_v_suy_tim = c(140, 91, 49),
    v021_u_tang_huyet_ap = c(177, 122, 55), vascular_disease = c(86, 58, 28),
    v039_am_ai_thao_uong = c(59, 37, 22), stroke_tia_embolism = c(41, 26, 15),
    v027_aa_tien_su_xuat_huyet = c(4, 2, 2), v045_as_benh_than_man = c(40, 20, 20),
    v036_aj_roi_loan_mo_mau = c(22, 15, 7),
    v044_ar_benh_phoi_man_tinh_hen_copd_gian_phe_quan = c(19, 13, 6),
    thyroid_disease = c(6, 4, 2), anaemia = c(89, 61, 28)
  )
  g <- d$admission_status != "concordant"
  for (v in names(binary_targets)) check(paste("Baseline binary counts:", v),
    c(sum(d[[v]] == 1), sum(d[[v]][!g] == 1), sum(d[[v]][g] == 1)), binary_targets[[v]])
  checks <- do.call(rbind, checks)
  write_csv(checks, file.path(output_dir, "validation", "manuscript_validation.csv"))
  checks
}
