setup_environment <- function(output_dir) {
  if (!requireNamespace("exact2x2", quietly = TRUE)) {
    stop("Install the required package first: install.packages('exact2x2')")
  }
  installed_exact2x2 <- as.character(utils::packageVersion("exact2x2"))
  if (installed_exact2x2 != "1.7.0") {
    warning(
      "Expected exact2x2 1.7.0; installed version is ",
      installed_exact2x2,
      ". Recheck numerical results against the manuscript before release.",
      call. = FALSE
    )
  }
  dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)
  for (x in c("tables", "figures", "validation")) {
    dir.create(file.path(output_dir, x), showWarnings = FALSE)
  }
  invisible(TRUE)
}
write_csv <- function(x, path) {
  utils::write.csv(x, path, row.names = FALSE, na = "", fileEncoding = "UTF-8")
}
fmt_n <- function(x, n) ifelse(n == 0, "—", sprintf("%d (%.1f)", x, 100 * x / n))
fmt_p <- function(x) ifelse(x < .001, "<0.001", sprintf("%.3f", x))
fmt_q <- function(x) {
  q <- quantile(x, c(.5, .25, .75), names = FALSE, type = 7)
  sprintf("%.1f [%.1f - %.1f]", q[1], q[2], q[3])
}
wilson <- function(x, n, conf = .95) {
  if (n == 0) {
    return(c(NA_real_, NA_real_))
  }
  z <- qnorm(1 - (1 - conf) / 2)
  p <- x / n
  den <- 1 + z^2 / n
  center <- (p + z^2 / (2 * n)) / den
  half <- z * sqrt(p * (1 - p) / n + z^2 / (4 * n^2)) / den
  100 * c(center - half, center + half)
}
fmt_prevalence <- function(x, n) {
  ci <- wilson(x, n)
  sprintf("%d (%.1f; %.1f - %.1f)", x, 100 * x / n, ci[1], ci[2])
}
crcl_category <- function(x) {
  cut(x, c(-Inf, 15, 30, 50, Inf),
    right = FALSE,
    labels = c("<15", "15 to <30", "30 to <50", ">=50")
  )
}
status_levels <- c("concordant", "underdosing", "overdosing", "renal_threshold")
status_labels <- c("Concordant", "Underdosing", "Overdosing", "Renal-threshold nonconcordance")
agents <- c("apixaban", "dabigatran", "edoxaban", "rivaroxaban")
transition_levels <- c(
  "Maintained concordance", "Resolved nonconcordance",
  "Persistent nonconcordance", "Newly observed nonconcordance"
)
