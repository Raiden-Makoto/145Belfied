# Run from the project root: Rscript scripts/docking/analyze_ranking.r
analyze_ranking <- function(args = commandArgs(trailingOnly = TRUE)) {
  status <- system2("bash", c("scripts/docking/run.sh", "python", "scripts/docking/analyze_ranking.py", shQuote(args)))
  if (status != 0L) stop("Pose-ranking diagnostic failed; inspect its local results and logs.")
  invisible(NULL)
}
if (sys.nframe() == 0L) analyze_ranking()
