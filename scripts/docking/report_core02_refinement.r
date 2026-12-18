report_core02_refinement <- function(args = commandArgs(trailingOnly = TRUE)) {
  if (length(args) != 1L) stop("Provide the completed restrained-refinement run directory.")
  status <- system2("bash", c("scripts/docking/run.sh", "python", "scripts/docking/report_core02_refinement.py", shQuote(args)))
  if (status != 0L) stop("Refinement reporting failed.")
  invisible(NULL)
}
if (sys.nframe() == 0L) report_core02_refinement()
