# Run from the project root: Rscript scripts/docking/prepare_michael_reference.r
prepare_michael_reference <- function() {
  status <- system2("bash", c("scripts/docking/run.sh", "python", "scripts/docking/prepare_michael_reference.py"))
  if (status != 0L) stop("Michael-reference preparation failed; inspect its local logs.")
  invisible(NULL)
}
if (sys.nframe() == 0L) prepare_michael_reference()
