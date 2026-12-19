his335_sensitivity <- function(args = commandArgs(trailingOnly = TRUE)) {
  status <- system2("bash", c("scripts/docking/run.sh", "python", "scripts/docking/his335_sensitivity.py", vapply(args, shQuote, character(1))))
  if (status != 0L) stop("His335 protonation sensitivity stopped; inspect its preparation or execution error before resuming.")
  invisible(NULL)
}
if (sys.nframe() == 0L) his335_sensitivity()
