# Run from the project root: Rscript scripts/docking/validate_ranking.r
validate_ranking <- function(args = commandArgs(trailingOnly = TRUE)) {
  status <- system2("bash", c("scripts/docking/run.sh", "python", "scripts/docking/validate_ranking.py", shQuote(args)))
  if (status != 0L) stop("External validation failed to execute; inspect its validation.json and local logs.")
  invisible(NULL)
}
if (sys.nframe() == 0L) validate_ranking()
