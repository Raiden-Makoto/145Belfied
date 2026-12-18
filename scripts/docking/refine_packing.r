refine_packing <- function(args = commandArgs(trailingOnly = TRUE)) {
  status <- system2("bash", c("scripts/docking/run.sh", "python", "scripts/docking/refine_packing.py", vapply(args, shQuote, character(1))))
  if (status != 0L) stop("Packing refinement stopped; inspect its output.")
  invisible(NULL)
}
if (sys.nframe() == 0L) refine_packing()
