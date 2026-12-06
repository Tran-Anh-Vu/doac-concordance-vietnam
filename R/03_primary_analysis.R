paired_metrics <- function(d, status = "any") {
  a <- if (status == "any") d$admission_status != "concordant" else d$admission_status == status
  z <- if (status == "any") d$discharge_status != "concordant" else d$discharge_status == status
  stopifnot(!anyNA(a), !anyNA(z), length(a) > 0)
  n <- length(a)
  b <- sum(a & !z)
  c <- sum(!a & z)
  result <- exact2x2::mcnemarExactDP(
    x = c, m = b + c, n = n, nullparm = 0,
    alternative = "two.sided", conf.level = .95, nmc = 0
  )
  ci <- 100 * unname(result$conf.int)
  data.frame(
    n = n, admission_n = sum(a), admission_pct = 100 * mean(a),
    discharge_n = sum(z), discharge_pct = 100 * mean(z), resolved = b, newly_observed = c,
    rd = 100 * mean(z - a), lower = ci[1], upper = ci[2], p_value = result$p.value
  )
}
primary_analysis <- function(d) {
  p <- d[d$paired, ]
  result <- do.call(rbind, lapply(c("concordant", "any", "underdosing", "overdosing", "renal_threshold"), function(s) {
    cbind(outcome = s, paired_metrics(p, s))
  }))
  rownames(result) <- NULL
  result
}
