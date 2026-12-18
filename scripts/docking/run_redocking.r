# Run from the project root: Rscript scripts/docking/run_redocking.r
run_redocking <- function(args = commandArgs(trailingOnly = TRUE)) {
  status <- system2("bash", c("scripts/docking/run.sh", "python", "scripts/docking/run_redocking.py", shQuote(args)))
  if (status != 0L) stop("Redocking execution/analysis failed; inspect the local benchmark status and logs.")
  invisible(NULL)
}
if (sys.nframe() == 0L) run_redocking()
