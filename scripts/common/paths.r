# Persist portable paths without exposing the local username or home directory.
public_path <- function(path) {
  root <- normalizePath(".", winslash = "/", mustWork = TRUE)
  resolved <- normalizePath(path, winslash = "/", mustWork = FALSE)
  prefix <- paste0(root, "/")
  if (startsWith(resolved, prefix)) {
    return(substring(resolved, nchar(prefix) + 1L))
  }
  if (identical(resolved, root)) return(".")
  paste0("[external]/", basename(resolved))
}
