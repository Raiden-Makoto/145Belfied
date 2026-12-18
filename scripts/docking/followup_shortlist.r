# Paired preparation/sampling follow-up using the project-local docking environment.
followup_shortlist <- function(args = commandArgs(trailingOnly = TRUE)) {
  status <- system2("bash", c("scripts/docking/run.sh", "python", "scripts/docking/followup_shortlist.py", shQuote(args)))
  if (status != 0L) stop("Shortlist follow-up stopped; inspect followup.json before resuming.")
  invisible(NULL)
}
if (sys.nframe() == 0L) followup_shortlist()
