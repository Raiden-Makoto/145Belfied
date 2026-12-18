# Run from the project root: Rscript scripts/docking/anchored_search.r
anchored_search <- function() {
  status <- system2("bash", c("scripts/docking/run.sh", "python", "scripts/docking/anchored_search.py"))
  if (status != 0L) stop("Staged anchored search failed; inspect its local outputs.")
  invisible(NULL)
}
if (sys.nframe() == 0L) anchored_search()
