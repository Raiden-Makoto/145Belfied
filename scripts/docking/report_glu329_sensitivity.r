report_glu329_sensitivity <- function(args = commandArgs(trailingOnly = TRUE)) {
  if (length(args) != 1L) stop("Provide the completed sensitivity run directory.")
  status <- system2("bash", c("scripts/docking/run.sh", "python", "scripts/docking/report_glu329_sensitivity.py", shQuote(args)))
  if (status != 0L) stop("Glu329 sensitivity analysis failed.")
  invisible(NULL)
}
if (sys.nframe() == 0L) report_glu329_sensitivity()
