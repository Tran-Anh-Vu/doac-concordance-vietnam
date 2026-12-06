smd_continuous <- function(x, g) {
  a <- x[!g]
  b <- x[g]
  abs(mean(a) - mean(b)) / sqrt((var(a) + var(b)) / 2)
}
smd_binary <- function(x, g) {
  a <- mean(x[!g])
  b <- mean(x[g])
  v <- (a * (1 - a) + b * (1 - b)) / 2
  if (v == 0) {
    return(if (a == b) 0 else Inf)
  }
  abs(a - b) / sqrt(v)
}
smd_categorical <- function(x, g, levels) {
  a <- as.numeric(prop.table(table(factor(x[!g], levels = levels))))
  b <- as.numeric(prop.table(table(factor(x[g], levels = levels))))
  keep <- (a + b) > 0
  a <- a[keep]
  b <- b[keep]
  if (length(a) <= 1) {
    return(0)
  }
  v <- ((diag(a) - tcrossprod(a)) + (diag(b) - tcrossprod(b))) / 2
  idx <- seq_len(length(a) - 1)
  delta <- (a - b)[idx]
  sqrt(drop(t(delta) %*% solve(v[idx, idx, drop = FALSE], delta)))
}
baseline_tables <- function(d) {
  g <- d$admission_status != "concordant"
  groups <- list(d, d[!g, ], d[g, ])
  rows <- list()
  tags <- character()
  add <- function(tag, label, values, smd = "") {
    rows[[length(rows) + 1]] <<- data.frame(
      Characteristic = label, Overall = values[1],
      Concordant = values[2], Nonconcordant = values[3], Absolute_SMD = smd, check.names = FALSE
    )
    tags <<- c(tags, tag)
  }
  continuous <- function(v, label, method = "median") {
    f <- if (method == "mean") function(x) sprintf("%.1f (%.1f)", mean(x), sd(x)) else fmt_q
    add(v, paste0(label, "*"), vapply(groups, function(z) f(z[[v]]), character(1)), sprintf("%.3f", smd_continuous(d[[v]], g)))
  }
  binary <- function(v, label) add(v, paste0(label, "†"), vapply(groups, function(z) fmt_n(sum(z[[v]] == 1), nrow(z)), character(1)), sprintf("%.3f", smd_binary(d[[v]] == 1, g)))
  categorical <- function(v, label, lev, lab = lev) {
    add(v, paste0(label, "‡"), rep("", 3), sprintf("%.3f", smd_categorical(d[[v]], g, lev)))
    for (i in seq_along(lev)) add(v, paste0("  ", lab[i]), vapply(groups, function(z) fmt_n(sum(z[[v]] == lev[i]), nrow(z)), character(1)))
  }
  continuous("age_years", "Age, years")
  categorical("sex_code", "Sex", c(1, 2), c("Male", "Female"))
  # Binary SMD for sex.
  rows[[2]]$Characteristic <- "Sex†"
  rows[[2]]$Absolute_SMD <- sprintf("%.3f", smd_binary(d$female, g))
  continuous("weight_kg", "Body weight, kg", "mean")
  binary("weight_le_60", "Body weight <=60 kg")
  continuous("bmi_source", "Body mass index, kg/m2")
  continuous("pulse_bpm", "Heart rate, beats/min")
  continuous("systolic_bp_mmhg", "Systolic blood pressure, mm Hg")
  continuous("v112_dh_creatinin_mcmol_l", "Serum creatinine, µmol/L")
  continuous("crcl_admission", "CrCl, mL/min")
  categorical("crcl_category_admission", "CrCl category, mL/min", levels(d$crcl_category_admission))
  categorical(
    "af_type", "Atrial fibrillation type", c("kich_phat", "dai_dang", "dai_dang_keo_dai", "vinh_vien"),
    c("Paroxysmal", "Persistent", "Long-standing persistent", "Permanent")
  )
  categorical("v080_cb_muc_o_trieu_chung_rung_nhi", "EHRA symptom class", 1:5, c("I", "IIa", "IIb", "III", "IV"))
  for (pair in list(
    c("v022_v_suy_tim", "Heart failure"), c("v021_u_tang_huyet_ap", "Hypertension"),
    c("vascular_disease", "Coronary or peripheral vascular disease"), c("v039_am_ai_thao_uong", "Diabetes mellitus"),
    c("stroke_tia_embolism", "History of stroke/TIA/systemic embolism"), c("v027_aa_tien_su_xuat_huyet", "History of bleeding"),
    c("v045_as_benh_than_man", "Chronic kidney disease"), c("v036_aj_roi_loan_mo_mau", "Dyslipidaemia"),
    c("v044_ar_benh_phoi_man_tinh_hen_copd_gian_phe_quan", "Chronic pulmonary disease"), c("thyroid_disease", "Thyroid disease")
  )) {
    binary(pair[1], pair[2])
  }
  continuous("hemoglobin_g_per_l", "Haemoglobin, g/L")
  binary("anaemia", "Anaemia")
  continuous("v105_da_so_luong_tieu_cau_g_l", "Platelet count, x10^9/L")
  continuous("v145_eo_uong_kinh_nhi_trai", "Left atrial diameter, mm")
  continuous("lvef_percent", "LVEF, %")
  continuous("cha2ds2_va_recalculated", "CHA2DS2-VA score")
  categorical("anticoagulant_drug_source_recorded", "DOAC prescribed at admission", agents, tools::toTitleCase(agents))
  categorical(
    "admission_source", "Source of admission DOAC-regimen information",
    c("Study-centre prescription", "External-facility prescription", "Recall-based medication history")
  )
  full <- do.call(rbind, rows)
  compact_tags <- c(
    "age_years", "sex_code", "weight_le_60", "crcl_admission", "crcl_category_admission", "af_type",
    "v022_v_suy_tim", "v045_as_benh_than_man", "v027_aa_tien_su_xuat_huyet", "stroke_tia_embolism",
    "hemoglobin_g_per_l", "anaemia", "cha2ds2_va_recalculated", "anticoagulant_drug_source_recorded", "admission_source"
  )
  header <- c("Characteristic", sprintf("%s (n = %d)", c("Overall", "Concordant", "Nonconcordant"), vapply(groups, nrow, integer(1))), "Absolute SMD")
  compact <- full[tags %in% compact_tags, ]
  names(full) <- names(compact) <- header
  list(compact = compact, full = full)
}
nonpaired_table <- function(d) {
  groups <- list(
    d[!d$paired & d$discharge_strategy == "Switched to VKA", ],
    d[!d$paired & d$discharge_strategy == "No OAC documented", ]
  )
  rows <- list()
  add <- function(label, fun) {
    rows[[length(rows) + 1]] <<- data.frame(Characteristic = label, VKA = fun(groups[[1]]), No_OAC = fun(groups[[2]]))
  }
  continuous <- function(v, label, digits = 1) {
    add(label, function(x) {
      v <- x[[v]]
      sprintf(paste0("%.", digits, "f [%.", digits, "f - %.", digits, "f]"), median(v), min(v), max(v))
    })
  }
  binary <- function(v, label) add(label, function(x) fmt_n(sum(x[[v]] == 1), nrow(x)))
  continuous("age_years", "Age, years")
  add("Male", function(x) fmt_n(sum(!x$female), nrow(x)))
  binary("female", "Female")
  continuous("weight_kg", "Body weight, kg")
  continuous("v090_cl_thoi_gian_nam_vien_ngay", "Length of stay, days")
  binary("v022_v_suy_tim", "Heart failure")
  binary("v045_as_benh_than_man", "Chronic kidney disease")
  binary("v027_aa_tien_su_xuat_huyet", "History of bleeding")
  binary("stroke_tia_embolism", "History of stroke/TIA/systemic embolism")
  continuous("crcl_admission", "Admission CrCl, mL/min")
  continuous("crcl_discharge", "Discharge CrCl, mL/min")
  add("Admission DOAC treatment", function(x) {
    reg <- paste(
      tools::toTitleCase(x$anticoagulant_drug_source_recorded),
      x$anticoagulant_dose_source_recorded, "mg", ifelse(x$anticoagulant_doses_per_day == 2, "twice daily",
        ifelse(x$anticoagulant_doses_per_day == 1, "once daily", paste(x$anticoagulant_doses_per_day, "times daily")))
    )
    t <- table(reg)
    paste(sprintf("%s (n=%d)", names(t), t), collapse = "; ")
  })
  for (i in seq_along(status_levels)) {
    add(paste("Admission:", status_labels[i]), local({
      s <- status_levels[i]
      function(x) fmt_n(sum(x$admission_status == s), nrow(x))
    }))
  }
  out <- do.call(rbind, rows)
  names(out) <- c("Characteristic", sprintf("%s (n = %d)", c("Switched to VKA", "No OAC documented at discharge"), vapply(groups, nrow, integer(1))))
  out
}
pattern_table <- function(p) {
  groups <- lapply(transition_levels, function(t) p[p$transition == t, ])
  rows <- list()
  add <- function(label, fun) {
    vals <- vapply(groups, function(x) fmt_n(sum(fun(x)), nrow(x)), character(1))
    rows[[length(rows) + 1]] <<- data.frame(Characteristic = label, t(vals), check.names = FALSE)
  }
  add("Agent switching", function(x) x$agent_switch)
  add("Same-agent dose/frequency adjustment", function(x) x$same_agent_adjustment)
  add("Unchanged regimen", function(x) !x$regimen_changed)
  add("Change in CrCl category", function(x) x$crcl_category_changed)
  add("Crossing a drug-specific CrCl decision threshold", function(x) x$crcl_threshold_crossed)
  add("Change in apixaban serum-creatinine criterion", function(x) x$apixaban_scr_changed)
  for (pattern in c("Regimen change only", "Patient-criteria change only", "Both changed", "Neither changed")) {
    add(pattern, local({
      pat <- pattern
      function(x) x$combined_pattern == pat
    }))
  }
  out <- do.call(rbind, rows)
  names(out) <- c("Characteristic", paste0(transition_levels, " (n = ", vapply(groups, nrow, integer(1)), ")"))
  out
}
contribution_table <- function(p) {
  sets <- list(
    "Agent switching" = p$agent_switch, "Same-agent dose/frequency adjustment" = p$same_agent_adjustment,
    "Unchanged regimen" = !p$regimen_changed, "Same-agent subtotal" = !p$agent_switch, "Overall" = rep(TRUE, nrow(p))
  )
  do.call(rbind, lapply(names(sets), function(label) {
    x <- p[sets[[label]], ]
    n <- nrow(x)
    t <- as.integer(table(factor(x$transition, levels = transition_levels)))
    out <- data.frame(Category = label, n = n, t(mapply(fmt_n, t, rep(n, 4))), check.names = FALSE)
    names(out)[3:6] <- transition_levels
    out[["Net change in nonconcordance, n"]] <- t[4] - t[2]
    out[["Contribution to overall paired RD, percentage points"]] <- sprintf("%.2f", 100 * (t[4] - t[2]) / nrow(p))
    out
  }))
}
matrix_table <- function(m, first_label, total_row = TRUE) {
  out <- data.frame(Row = rownames(m), unclass(m), check.names = FALSE)
  names(out)[1] <- first_label
  if (total_row) {
    last <- data.frame("Total", t(colSums(m)), check.names = FALSE)
    names(last) <- names(out)
    out <- rbind(out, last)
  }
  rownames(out) <- NULL
  out
}
drug_table <- function(p) {
  rows <- list()
  for (drug in c(agents, "Overall")) {
    for (assessment in c("Admission", "Discharge", "Discharge, CrCl >=50")) {
      adm <- assessment == "Admission"
      agent <- if (adm) p$anticoagulant_drug_source_recorded else p$anticoagulant_drug_discharge_final
      keep <- if (drug == "Overall") rep(TRUE, nrow(p)) else agent == drug
      if (assessment == "Discharge, CrCl >=50") keep <- keep & p$crcl_discharge >= 50
      s <- if (adm) p$admission_status[keep] else p$discharge_status[keep]
      n <- length(s)
      counts <- as.integer(table(factor(s, levels = status_levels)))
      cells <- if (n) mapply(fmt_n, counts, rep(n, 4)) else rep("—", 4)
      out <- data.frame(Agent = tools::toTitleCase(drug), Assessment = assessment, n = n, t(cells), check.names = FALSE)
      names(out)[4:7] <- status_labels
      rows[[length(rows) + 1]] <- out
    }
  }
  do.call(rbind, rows)
}
renal_table <- function(d, p, strategy_p) {
  groups <- c(list(d), lapply(levels(d$crcl_category_discharge), function(cat) d[d$crcl_category_discharge == cat, ]))
  rows <- list()
  for (label in c("Continued DOAC", "Switched to VKA", "No OAC documented", "Concordant", "Nonconcordant", status_labels[-1])) {
    vals <- vapply(groups, function(x) {
      if (label %in% c("Continued DOAC", "Switched to VKA", "No OAC documented")) {
        return(fmt_n(sum(x$discharge_strategy == label), nrow(x)))
      }
      x <- x[x$paired, ]
      n <- nrow(x)
      count <- if (label == "Concordant") {
        sum(x$discharge_status == "concordant")
      } else if (label == "Nonconcordant") {
        sum(x$discharge_status != "concordant")
      } else {
        sum(x$discharge_status == status_levels[match(label, status_labels)])
      }
      fmt_n(count, n)
    }, character(1))
    rows[[length(rows) + 1]] <- data.frame(Strategy = label, t(vals), check.names = FALSE)
  }
  out <- do.call(rbind, rows)
  names(out) <- c("Strategy", "Overall", levels(d$crcl_category_discharge))
  out[["P value (strategy only)"]] <- c(fmt_p(strategy_p), rep("", nrow(out) - 1))
  out
}
html_escape <- function(x) {
  x <- gsub("&", "&amp;", x, fixed = TRUE)
  x <- gsub("<", "&lt;", x, fixed = TRUE)
  gsub(">", "&gt;", x, fixed = TRUE)
}
export_table <- function(x, stem, title, note, output_dir) {
  write_csv(x, file.path(output_dir, "tables", paste0(stem, ".csv")))
  esc <- function(x) html_escape(as.character(x))
  html <- c(
    '<!doctype html><html lang="en-GB"><meta charset="utf-8">',
    "<style>body{font-family:Arial,sans-serif;margin:32px;color:#222}table{border-collapse:collapse;font-size:12px}th,td{padding:7px 10px;border-bottom:1px solid #ddd;text-align:right}th:first-child,td:first-child{text-align:left}th{background:#f5f5f5}caption{text-align:left;font-size:16px;font-weight:bold;margin-bottom:12px}p{font-size:12px;max-width:1100px}</style>",
    paste0("<table><caption>", esc(title), "</caption><thead><tr><th>", paste(esc(names(x)), collapse = "</th><th>"), "</th></tr></thead><tbody>"),
    apply(x, 1, function(row) paste0("<tr><td>", paste(esc(row), collapse = "</td><td>"), "</td></tr>")),
    paste0("</tbody></table><p>", esc(note), "</p></html>")
  )
  writeLines(html, file.path(output_dir, "tables", paste0(stem, ".html")), useBytes = TRUE)
}
create_tables <- function(d, primary, secondary, sensitivity, output_dir) {
  b <- baseline_tables(d)
  p <- secondary$paired
  baseline_note <- "Values are mean (SD), median [Q1, Q3], or n (%). * SMD: average group variance; † binary SMD: average Bernoulli variance; ‡ global multilevel SMD: Mahalanobis distance. No baseline hypothesis tests."
  tables <- list(Table_1 = b$compact, Supplementary_Table_S1 = b$full)
  titles <- c(
    Table_1 = "Table 1. Baseline characteristics by DOAC-regimen concordance at admission",
    Supplementary_Table_S1 = "Table S1. Full baseline characteristics by DOAC-regimen concordance at admission"
  )
  t2 <- data.frame(
    Outcome = c("Concordant regimen", "Any regimen nonconcordance", status_labels[-1]),
    Admission = mapply(fmt_prevalence, primary$admission_n, primary$n),
    Discharge = mapply(fmt_prevalence, primary$discharge_n, primary$n),
    RD = sprintf("%.1f (%.1f to %.1f)", primary$rd, primary$lower, primary$upper), P = fmt_p(primary$p_value), check.names = FALSE
  )
  names(t2)[4:5] <- c("Paired RD, percentage points (95% CI)", "P value")
  tables$Table_2 <- t2
  m <- secondary$transition_matrix
  dimnames(m) <- list(status_labels, c(status_labels, "Switched to VKA", "No OAC documented at discharge"))
  tables$Table_3 <- matrix_table(m, "Admission status")
  m <- secondary$agent_matrix
  dimnames(m) <- list(tools::toTitleCase(agents), tools::toTitleCase(agents))
  t4 <- matrix_table(m, "Admission DOAC", FALSE)
  t4$Total <- rowSums(m)
  tables$Table_4 <- t4
  tables$Table_5 <- drug_table(p)
  tables$Table_6 <- renal_table(d, p, secondary$strategy_p)
  s <- sensitivity$results
  tables$Table_7 <- data.frame(
    Analysis = s$Analysis, n = s$n,
    Admission = mapply(fmt_n, s$admission_n, s$n), Discharge = mapply(fmt_n, s$discharge_n, s$n),
    RD = sprintf("%.1f (%.1f to %.1f)", s$rd, s$lower, s$upper), P = fmt_p(s$p_value), check.names = FALSE
  )
  names(tables$Table_7)[3:6] <- c(
    "Admission nonconcordance", "Discharge nonconcordance",
    "Paired RD, percentage points (95% CI)", "P value"
  )
  tables$Supplementary_Table_S2 <- nonpaired_table(d)
  tables$Supplementary_Table_S3 <- pattern_table(p)
  tables$Supplementary_Table_S4 <- contribution_table(p)
  tables$Supplementary_Table_S5 <- do.call(rbind, lapply(names(sensitivity$reclassification), function(label) {
    cbind(Comparison = label, sensitivity$reclassification[[label]])
  }))
  titles <- c(titles,
    Table_2 = "Table 2. Paired change in DOAC-regimen concordance (n = 219)",
    Table_3 = "Table 3. Admission regimen status and discharge anticoagulation status (n = 226)",
    Table_4 = "Table 4. Transitions in DOAC agent among the paired cohort (n = 219)",
    Table_5 = "Table 5. Drug-specific regimen concordance, including discharge CrCl >=50 mL/min",
    Table_6 = "Table 6. Discharge anticoagulation strategies and concordance by renal function (n = 226)",
    Table_7 = "Table 7. Sensitivity analyses of the primary paired risk difference",
    Supplementary_Table_S2 = "Table S2. Characteristics of patients without an evaluable discharge DOAC regimen (n = 7)",
    Supplementary_Table_S3 = "Table S3. Regimen and patient-related classification-criteria changes (n = 219)",
    Supplementary_Table_S4 = "Table S4. Concordance transitions and descriptive contributions to the overall paired RD",
    Supplementary_Table_S5 = "Table S5. Reclassification under alternative guideline and renal-function approaches"
  )
  notes <- list(
    Table_1 = baseline_note, Supplementary_Table_S1 = baseline_note,
    Table_2 = "Prevalences: n (%; Wilson 95% CI). RD: discharge minus admission, melding-based exact 95% CI. Two-sided exact McNemar test.",
    Table_3 = "Values are n. The first four discharge columns form the paired cohort (219); the final two contain 7 alternative discharge pathways. Renal-threshold nonconcordance takes priority.",
    Table_4 = sprintf("Values are n. Same-agent diagonal: %d/%d; off-diagonal switches: %d/%d.", sum(!p$agent_switch), nrow(p), sum(p$agent_switch), nrow(p)),
    Table_5 = "Values are n (%), within each agent/assessment stratum. The CrCl >=50 subgroup is a subset of discharge observations. A dash means no observations.",
    Table_6 = "Strategy percentages use the full CrCl stratum; concordance percentages use patients continuing a DOAC. Fisher-Freeman-Halton exact test for strategy only; no concordance hypothesis test.",
    Table_7 = "Values are n (%). Eight sensitivity analyses plus the primary cohort. RD: discharge minus admission; melding-based exact 95% CI and two-sided exact McNemar test.",
    Supplementary_Table_S2 = "Continuous variables: median [range]; categories: n (%). No evaluable discharge DOAC regimen was available.",
    Supplementary_Table_S3 = "Percentages use transition-group denominators. Regimen rows and combined patterns are mutually exclusive within their own sections; patient-criteria component rows may overlap.",
    Supplementary_Table_S4 = "Percentages use each row denominator. Net change = newly observed minus resolved. Contributions = 100 x net change / 219. Subtotal and overall are not independent categories. Descriptive, not causal.",
    Supplementary_Table_S5 = "Matrix values are n. Reclassified = row total minus diagonal, percentage of the reference row. Total reclassified counts any four-state change, divided by 219. CKD-EPI estimates are absolute mL/min, not indexed."
  )
  for (name in names(tables)) export_table(tables[[name]], name, titles[[name]], notes[[name]], output_dir)
  write_csv(primary, file.path(output_dir, "tables", "primary_inference_numeric.csv"))
  write_csv(sensitivity$results, file.path(output_dir, "tables", "sensitivity_inference_numeric.csv"))
  write_csv(secondary$transition_proportions, file.path(output_dir, "tables", "transition_proportions_numeric.csv"))
  write_csv(secondary$conditional_proportions, file.path(output_dir, "tables", "conditional_transition_proportions_numeric.csv"))
  tables
}
