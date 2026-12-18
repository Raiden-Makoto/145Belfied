# Run from the project root: Rscript scripts/docking/prepare_redocking.r
prepare_redocking <- function(args = commandArgs(trailingOnly = TRUE)) {
  status <- system2("bash", c("scripts/docking/run.sh", "python", "scripts/docking/prepare_redocking.py", shQuote(args)))
  if (status != 0L) stop("Redocking preparation failed; inspect the local preparation logs.")
  invisible(NULL)
}
if (sys.nframe() == 0L) prepare_redocking()
