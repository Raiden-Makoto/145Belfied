# Run from the project root: Rscript scripts/docking/prepare_redocking.r
prepare_redocking <- function() {
  status <- system2("bash", c("scripts/docking/run.sh", "python", "scripts/docking/prepare_redocking.py"))
  if (status != 0L) stop("Redocking preparation failed; inspect the local preparation logs.")
  invisible("tools/2Q3Z/redocking/preparation.json")
}
if (sys.nframe() == 0L) prepare_redocking()
