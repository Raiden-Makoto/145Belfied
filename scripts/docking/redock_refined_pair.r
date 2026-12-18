redock_refined_pair <- function(args = commandArgs(trailingOnly = TRUE)) {
  status <- system2("bash", c("scripts/docking/run.sh", "python", "scripts/docking/redock_refined_pair.py", shQuote(args)))
  if (status != 0L) stop("Paired redocking stopped; inspect its preparation or execution error before resuming.")
  invisible(NULL)
}
if (sys.nframe() == 0L) redock_refined_pair()
