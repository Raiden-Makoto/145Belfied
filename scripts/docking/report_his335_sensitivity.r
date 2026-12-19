report_his335_sensitivity <- function(args = commandArgs(trailingOnly = TRUE)) {
  if (length(args) != 1L) stop("Provide the completed His335 sensitivity run directory.")
  status <- system2("bash", c("scripts/docking/run.sh", "python", "scripts/docking/report_his335_sensitivity.py", shQuote(args)))
  if (status != 0L) stop("His335 protonation-sensitivity analysis failed.")
  invisible(NULL)
}
if (sys.nframe() == 0L) report_his335_sensitivity()
