# Execute the balanced ensemble plan in the project-local Conda environment.
dock_ligand_ensemble <- function(args = commandArgs(trailingOnly = TRUE)) {
  status <- system2("bash", c("scripts/docking/run.sh", "python", "scripts/docking/dock_ligand_ensemble.py", shQuote(args)))
  if (status != 0L) stop("Ensemble docking stopped; inspect docking.json before resuming.")
  invisible(NULL)
}
if (sys.nframe() == 0L) dock_ligand_ensemble()
