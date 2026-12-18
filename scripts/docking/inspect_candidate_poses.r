# Inspect saved poses; this entry point does not launch docking searches.
inspect_candidate_poses <- function(args = commandArgs(trailingOnly = TRUE)) {
  status <- system2("bash", c("scripts/docking/run.sh", "python", "scripts/docking/inspect_candidate_poses.py", shQuote(args)))
  if (status != 0L) stop("Pose inspection failed; inspect its output.")
  invisible(NULL)
}
if (sys.nframe() == 0L) inspect_candidate_poses()
