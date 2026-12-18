refine_core02 <- function(args = commandArgs(trailingOnly = TRUE)) {
  status <- system2("bash", c("scripts/docking/run.sh", "python", "scripts/docking/refine_core02.py", shQuote(args)))
  if (status != 0L) stop("Restrained geometry-feasibility test stopped; inspect its output.")
  invisible(NULL)
}
if (sys.nframe() == 0L) refine_core02()
