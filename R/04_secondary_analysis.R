renal_decision_state <- function(drug, x) {
  if (drug == "apixaban") ifelse(x < 15, 0, ifelse(x < 30, 1, 2)) else if (drug == "dabigatran") ifelse(x < 30, 0, 1) else if (drug == "edoxaban") ifelse(x < 15, 0, ifelse(x <= 50, 1, 2)) else if (drug == "rivaroxaban") ifelse(x < 15, 0, ifelse(x < 50, 1, 2)) else stop("Unknown DOAC.")
}
secondary_analysis <- function(d) {
  p <- d[d$paired, ]
  a <- p$admission_status == "concordant"
  z <- p$discharge_status == "concordant"
  p$transition <- ifelse(a & z, transition_levels[1], ifelse(!a & z, transition_levels[2],
    ifelse(!a & !z, transition_levels[3], transition_levels[4])
  ))
  p$agent_switch <- p$anticoagulant_drug_source_recorded != p$anticoagulant_drug_discharge_final
  p$same_agent_adjustment <- !p$agent_switch & (
    abs(p$anticoagulant_dose_source_recorded - p$anticoagulant_dose_discharge) > 1e-8 |
      p$anticoagulant_doses_per_day != p$anticoagulant_doses_per_day_discharge)
  p$regimen_changed <- p$agent_switch | p$same_agent_adjustment
  p$regimen_change <- ifelse(p$agent_switch, "Agent switching",
    ifelse(p$same_agent_adjustment, "Same-agent dose/frequency adjustment", "Unchanged regimen")
  )
  p$crcl_category_changed <- p$crcl_category_admission != p$crcl_category_discharge
  p$crcl_threshold_crossed <- vapply(seq_len(nrow(p)), function(i) {
    involved <- unique(c(p$anticoagulant_drug_source_recorded[i], p$anticoagulant_drug_discharge_final[i]))
    any(vapply(involved, function(drug) {
      renal_decision_state(drug, p$crcl_admission[i]) !=
        renal_decision_state(drug, p$crcl_discharge[i])
    }, logical(1)))
  }, logical(1))
  api <- p$anticoagulant_drug_source_recorded == "apixaban" | p$anticoagulant_drug_discharge_final == "apixaban"
  p$apixaban_scr_changed <- api & ((p$v112_dh_creatinin_mcmol_l >= 133) != (p$creatinine_discharge_umol_l >= 133))
  p$patient_criteria_changed <- p$crcl_threshold_crossed | p$apixaban_scr_changed
  p$combined_pattern <- ifelse(p$regimen_changed & !p$patient_criteria_changed, "Regimen change only",
    ifelse(!p$regimen_changed & p$patient_criteria_changed, "Patient-criteria change only",
      ifelse(p$regimen_changed & p$patient_criteria_changed, "Both changed", "Neither changed")
    )
  )
  transitions <- table(
    factor(d$admission_status, levels = status_levels),
    factor(ifelse(d$paired, d$discharge_status, ifelse(d$discharge_strategy == "Switched to VKA", "VKA", "No OAC")),
      levels = c(status_levels, "VKA", "No OAC")
    )
  )
  agent_matrix <- table(
    factor(p$anticoagulant_drug_source_recorded, levels = agents),
    factor(p$anticoagulant_drug_discharge_final, levels = agents)
  )
  desc <- data.frame(transition = transition_levels, n = as.integer(table(factor(p$transition, levels = transition_levels))))
  desc$pct <- 100 * desc$n / nrow(p)
  cis <- t(vapply(desc$n, function(n) wilson(n, nrow(p)), numeric(2)))
  desc$lower <- cis[, 1]
  desc$upper <- cis[, 2]
  conditional <- data.frame(
    measure = c("Resolved among admission nonconcordance", "Newly observed among admission concordance"),
    numerator = c(sum(!a & z), sum(a & !z)), denominator = c(sum(!a), sum(a))
  )
  conditional$pct <- 100 * conditional$numerator / conditional$denominator
  cis <- t(mapply(wilson, conditional$numerator, conditional$denominator))
  conditional$lower <- cis[, 1]
  conditional$upper <- cis[, 2]
  strategy <- table(
    factor(d$discharge_strategy, levels = c("Continued DOAC", "Switched to VKA", "No OAC documented")),
    factor(d$crcl_category_discharge, levels = levels(d$crcl_category_discharge))
  )
  strategy_p <- fisher.test(strategy, workspace = 2e7)$p.value
  list(
    paired = p, transition_matrix = transitions, agent_matrix = agent_matrix,
    transition_proportions = desc, conditional_proportions = conditional,
    strategy_matrix = strategy, strategy_p = strategy_p
  )
}
