# Review existing candidate adducts without running docking or changing inputs.
review_candidate_adducts <- function(args = commandArgs(trailingOnly = TRUE)) {
  status <- system2("bash", c("scripts/docking/run.sh", "python",
                             "scripts/docking/review_candidate_adducts.py", shQuote(args)))
  if (status != 0L) stop("Candidate chemistry review failed; inspect its output.")
  invisible(NULL)
}
if (sys.nframe() == 0L) review_candidate_adducts()
