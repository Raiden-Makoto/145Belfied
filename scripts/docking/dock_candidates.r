# Exploratory docking of the reviewed pilot, using the project docking Conda environment.
dock_candidates <- function(args = commandArgs(trailingOnly = TRUE)) {
  status <- system2("bash", c("scripts/docking/run.sh", "python", "scripts/docking/dock_candidates.py", shQuote(args)))
  if (status != 0L) stop("Candidate docking stopped; inspect docking.json before resuming.")
  invisible(NULL)
}
if (sys.nframe() == 0L) dock_candidates()
