# Run from the project root, passing the completed ranking-results directory.
analyze_protonation <- function(args = commandArgs(trailingOnly = TRUE)) {
  if (length(args) != 1L) stop("Pass one completed ranking-results directory.")
  status <- system2("bash", c("scripts/docking/run.sh", "python", "scripts/docking/analyze_protonation.py", shQuote(args)))
  if (status != 0L) stop("His335 sensitivity analysis failed; inspect its local outputs.")
  invisible(NULL)
}
if (sys.nframe() == 0L) analyze_protonation()
