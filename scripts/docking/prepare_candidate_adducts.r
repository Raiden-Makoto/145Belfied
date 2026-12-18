# Run from the project root; all dependencies use the docking Conda environment.
prepare_candidate_adducts <- function(args = commandArgs(trailingOnly = TRUE)) {
  status <- system2("bash", c("scripts/docking/run.sh", "python",
                             "scripts/docking/prepare_candidate_adducts.py", shQuote(args)))
  if (status != 0L) stop("Candidate adduct preparation failed; inspect the output manifest.")
  invisible(NULL)
}
if (sys.nframe() == 0L) prepare_candidate_adducts()
