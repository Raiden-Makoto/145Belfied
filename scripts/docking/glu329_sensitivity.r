glu329_sensitivity <- function(args = commandArgs(trailingOnly = TRUE)) {
  status <- system2("bash", c("scripts/docking/run.sh", "python", "scripts/docking/glu329_sensitivity.py", shQuote(args)))
  if (status != 0L) stop("Glu329 sensitivity stopped; inspect experiment.json before resuming.")
  invisible(NULL)
}
if (sys.nframe() == 0L) glu329_sensitivity()
