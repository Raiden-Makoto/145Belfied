audit_strain_contacts <- function(args = commandArgs(trailingOnly = TRUE)) {
  status <- system2("bash", c("scripts/docking/run.sh", "python", "scripts/docking/audit_strain_contacts.py", shQuote(args)))
  if (status != 0L) stop("Strain/contact audit stopped; inspect the reported error.")
  invisible(NULL)
}
if (sys.nframe() == 0L) audit_strain_contacts()
