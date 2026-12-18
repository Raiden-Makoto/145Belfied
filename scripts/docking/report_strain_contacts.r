report_strain_contacts <- function(args = commandArgs(trailingOnly = TRUE)) {
  if (length(args) != 1L) stop("Provide the completed strain/contact audit directory.")
  status <- system2("bash", c("scripts/docking/run.sh", "python", "scripts/docking/report_strain_contacts.py", shQuote(args)))
  if (status != 0L) stop("Strain/contact reporting failed.")
  invisible(NULL)
}
if (sys.nframe() == 0L) report_strain_contacts()
