# Validate and summarize a completed balanced ligand-ensemble run.
report_ensemble_docking <- function(args = commandArgs(trailingOnly = TRUE)) {
  if (length(args) != 1L) stop("Provide the completed ensemble docking run directory.")
  status <- system2("bash", c("scripts/docking/run.sh", "python", "scripts/docking/report_ensemble_docking.py", shQuote(args)))
  if (status != 0L) stop("Ensemble analysis failed; inspect the reported error.")
  invisible(NULL)
}
if (sys.nframe() == 0L) report_ensemble_docking()
