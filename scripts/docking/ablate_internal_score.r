# Run from the project root: Rscript scripts/docking/ablate_internal_score.r
ablate_internal_score <- function() {
  status <- system2("bash", c("scripts/docking/run.sh", "python", "scripts/docking/ablate_internal_score.py"))
  if (status != 0L) stop("Internal-score ablation failed; inspect its local outputs.")
  invisible(NULL)
}
if (sys.nframe() == 0L) ablate_internal_score()
