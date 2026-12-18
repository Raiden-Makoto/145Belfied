# Run from the project root: Rscript scripts/docking/mechanistic_search.r
mechanistic_search <- function() {
  status <- system2("bash", c("scripts/docking/run.sh", "python", "scripts/docking/mechanistic_search.py"))
  if (status != 0L) stop("Mechanism-guided search failed; inspect its local outputs.")
  invisible(NULL)
}
if (sys.nframe() == 0L) mechanistic_search()
