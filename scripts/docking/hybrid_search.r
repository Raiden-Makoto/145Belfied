# Run from the project root: Rscript scripts/docking/hybrid_search.r
hybrid_search <- function() {
  status <- system2("bash", c("scripts/docking/run.sh", "python", "scripts/docking/hybrid_search.py"))
  if (status != 0L) stop("Experimental hybrid search failed; inspect its local outputs.")
  invisible(NULL)
}
if (sys.nframe() == 0L) hybrid_search()
