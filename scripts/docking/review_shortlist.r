review_shortlist <- function(args = commandArgs(trailingOnly = TRUE)) {
  status <- system2("bash", c("scripts/docking/run.sh", "python", "scripts/docking/review_shortlist.py", vapply(args, shQuote, character(1))))
  if (status != 0L) stop("Shortlist review failed.")
  invisible(NULL)
}
if (sys.nframe() == 0L) review_shortlist()
