if (.Platform$OS.type == "windows") invisible(try(Sys.setlocale("LC_CTYPE", "English_United States.utf8"), silent = TRUE))
filearg <- grep("^--file=", commandArgs(FALSE), value = TRUE)
script <- if (length(filearg)) sub("^--file=", "", filearg[1]) else "R/run_all.R"
root <- normalizePath(file.path(dirname(script), ".."), winslash = "/", mustWork = TRUE)
for (f in c(
  "00_setup.R", "01_data_preparation.R", "02_concordance_algorithm.R",
  "03_primary_analysis.R", "04_secondary_analysis.R", "05_sensitivity_analysis.R", "06_tables.R", "07_figures.R"
)) {
  source(file.path(root, "R", f), encoding = "UTF-8")
}
args <- commandArgs(TRUE)
option <- function(name, default) {
  idx <- match(name, args)
  if (is.na(idx)) {
    return(default)
  }
  if (idx == length(args)) stop("Missing value for ", name)
  args[idx + 1]
}
if ("--self-test" %in% args) {
  algorithm_self_tests()
  cat("Classification boundary self-tests passed.\n")
  quit(status = 0)
}
input <- option("--input", Sys.getenv("DOAC_DATA", file.path(root, "data", "private", "clean_data.csv")))
output <- option("--output", file.path(root, "outputs"))
setup_environment(output)
algorithm_self_tests()
d <- classify_dataset(prepare_data(input))
primary <- primary_analysis(d)
secondary <- secondary_analysis(d)
sensitivity <- sensitivity_analysis(d)
tables <- create_tables(d, primary, secondary, sensitivity, output)
create_figures(d, secondary, output)
source(file.path(root, "R", "validate_manuscript.R"), encoding = "UTF-8")
validation <- validate_manuscript(d, primary, secondary, sensitivity, tables, output)
capture.output(sessionInfo(), file = file.path(output, "validation", "sessionInfo.txt"))
versions <- data.frame(package = c("R", "exact2x2"), version = c(as.character(getRversion()), as.character(utils::packageVersion("exact2x2"))))
write_csv(versions, file.path(output, "validation", "package_versions.csv"))
cat(sprintf("Completed: %d analysis records, %d paired; 12 tables and 2 figures.\n", nrow(d), sum(d$paired)))
cat(sprintf("Manuscript validation: %d/%d checks passed.\n", sum(validation$passed), nrow(validation)))
if (!all(validation$passed)) {
  msg <- "See validation/manuscript_validation.csv: one or more manuscript comparison targets differ from the supplied analysis dataset."
  if ("--strict-manuscript" %in% args) stop(msg) else warning(msg, call. = FALSE)
}
