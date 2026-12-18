# Prepare and validate geometry ensembles; write a plan without launching docking.
prepare_ligand_ensemble <- function(args = commandArgs(trailingOnly = TRUE)) {
  status <- system2("bash", c("scripts/docking/run.sh", "python", "scripts/docking/prepare_ligand_ensemble.py", shQuote(args)))
  if (status != 0L) stop("Ligand ensemble preparation failed; inspect its manifest.")
  invisible(NULL)
}
if (sys.nframe() == 0L) prepare_ligand_ensemble()
