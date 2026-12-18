report_packing_refinement <- function(args = commandArgs(trailingOnly = TRUE)) {
  if (length(args) != 1L) stop("Provide the completed packing-refinement directory.")
  status <- system2("bash", c("scripts/docking/run.sh", "python", "scripts/docking/report_packing_refinement.py", shQuote(args)))
  if (status != 0L) stop("Packing-refinement report failed.")
  invisible(NULL)
}
if (sys.nframe() == 0L) report_packing_refinement()
