reclassification_matrix <- function(reference, alternative) {
  m <- table(factor(reference, levels = status_levels), factor(alternative, levels = status_levels))
  out <- data.frame(reference_status = status_labels, unclass(m), check.names = FALSE)
  names(out)[2:5] <- status_labels
  out[["Total, n"]] <- rowSums(m)
  r <- rowSums(m) - diag(m)
  out[["Reclassified, n (%)"]] <- mapply(fmt_n, r, rowSums(m))
  total <- data.frame(reference_status = "Total", as.list(colSums(m)), check.names = FALSE)
  names(total)[2:5] <- status_labels
  total[["Total, n"]] <- sum(m)
  total[["Reclassified, n (%)"]] <- fmt_n(sum(r), sum(m))
  rbind(out, total)
}
sensitivity_analysis <- function(d) {
  p <- d[d$paired, ]
  specs <- list(
    "Primary paired cohort" = rep(TRUE, nrow(p)),
    "Excluding patients with documented acute kidney injury" = p$v065_bm_suy_than_cap != 1,
    "Excluding edoxaban use at either time point" = p$anticoagulant_drug_source_recorded != "edoxaban" & p$anticoagulant_drug_discharge_final != "edoxaban",
    "Same DOAC agent at admission and discharge" = p$anticoagulant_drug_source_recorded == p$anticoagulant_drug_discharge_final,
    "CrCl >=15 mL/min at both time points" = p$crcl_admission >= 15 & p$crcl_discharge >= 15,
    "Stable CrCl category between admission and discharge" = p$crcl_category_admission == p$crcl_category_discharge
  )
  result <- do.call(rbind, lapply(names(specs), function(label) cbind(Analysis = label, paired_metrics(p[specs[[label]], ]))))
  acc <- classify_dataset(d, "ACC_AHA_2023")
  acc <- acc[acc$paired, ]
  ckd <- classify_dataset(d, renal_method = "CKD_EPI")
  ckd <- ckd[ckd$paired, ]
  result <- rbind(
    result,
    cbind(Analysis = "Alternative guideline criteria (2023 ACC/AHA/ACCP/HRS)", paired_metrics(acc)),
    cbind(Analysis = "Alternative renal-function estimate (2021 CKD-EPI)", paired_metrics(ckd)),
    cbind(Analysis = "Restricted to documented pre-admission prescriptions", paired_metrics(p[p$admission_source != "Recall-based medication history", ]))
  )
  rownames(result) <- NULL
  stopifnot(nrow(result) == 9, all((result$lower <= 0 & result$upper >= 0) == (result$p_value >= .05)))
  matrices <- list(
    "ACC/AHA 2023 vs ESC/EHRA - Admission" = reclassification_matrix(p$admission_status, acc$admission_status),
    "ACC/AHA 2023 vs ESC/EHRA - Discharge" = reclassification_matrix(p$discharge_status, acc$discharge_status),
    "CKD-EPI 2021 vs Cockcroft-Gault - Admission" = reclassification_matrix(p$admission_status, ckd$admission_status),
    "CKD-EPI 2021 vs Cockcroft-Gault - Discharge" = reclassification_matrix(p$discharge_status, ckd$discharge_status)
  )
  list(results = result, reclassification = matrices)
}
