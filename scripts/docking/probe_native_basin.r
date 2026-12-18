# Run from the project root: Rscript scripts/docking/probe_native_basin.r
probe_native_basin <- function() {
  status <- system2("bash", c("scripts/docking/run.sh", "python", "scripts/docking/probe_native_basin.py"))
  if (status != 0L) stop("Native-basin control failed; inspect its local outputs.")
  invisible(NULL)
}
if (sys.nframe() == 0L) probe_native_basin()
