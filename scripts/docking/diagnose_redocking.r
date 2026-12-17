# Run from the project root: Rscript scripts/docking/diagnose_redocking.r
# Add --run-amide-control to repeat the unchanged benchmark with explicit rigid amides.
run_diagnosis <- function(args = commandArgs(trailingOnly = TRUE)) {
  status <- system2("bash", c("scripts/docking/run.sh", "python", "scripts/docking/diagnose_redocking.py", args))
  if (status != 0L) stop("Redocking diagnosis failed; inspect the local diagnostic outputs.")
  invisible(NULL)
}
if (sys.nframe() == 0L) run_diagnosis()
