report_packing_redocking <- function(args = commandArgs(trailingOnly = TRUE)) {
  if (length(args) != 1L) stop("Provide the completed packing-redocking run directory.")
  status <- system2("bash", c("scripts/docking/run.sh", "python", "scripts/docking/report_packing_redocking.py", shQuote(args)))
  if (status != 0L) stop("Packing-redocking analysis failed.")
  invisible(NULL)
}
if (sys.nframe() == 0L) report_packing_redocking()
