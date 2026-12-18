# Run from the project root: Rscript scripts/screening/classify_warheads.r
classify_warheads <- function() {
  status <- system2("bash", c("scripts/docking/run.sh", "python", "scripts/screening/classify_warheads.py"))
  if (status != 0L) stop("Structural warhead review failed.")
  invisible(NULL)
}
if (sys.nframe() == 0L) classify_warheads()
