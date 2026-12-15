# Update the two run-specific paths in the shared sampling configuration.
# Run from the project root, passing the folder created by prepare_inputs.r:
# Rscript scripts/generation/prepare_sampling.r runs/<timestamp>
source("scripts/common/paths.r")
prepare_sampling <- function(run_dir) {
  run_dir <- sub("/+$", "", run_dir)
  smiles_file <- file.path(run_dir, "seeds.smi")
  if (!file.exists(smiles_file)) {
    stop("Seed input does not exist: ", public_path(smiles_file))
  }

  config_file <- file.path("runs", "sampling.toml")
  config <- readLines(config_file)
  paths <- c(
    smiles_file = smiles_file,
    output_file = file.path(run_dir, "generated.csv")
  )
  for (key in names(paths)) {
    index <- which(grepl(paste0("^", key, "\\s*="), config))
    if (length(index) != 1L) {
      stop("Expected exactly one ", key, " setting in ", config_file)
    }
    config[index] <- paste(key, "=", encodeString(paths[[key]], quote = '"'))
  }
  writeLines(config, config_file)
  message("Updated ", config_file, " for: ", public_path(run_dir))
}

if (sys.nframe() == 0L) {
  args <- commandArgs(trailingOnly = TRUE)
  if (length(args) != 1L) {
    stop("Usage: Rscript scripts/generation/prepare_sampling.r runs/<timestamp>")
  }
  prepare_sampling(args[[1]])
}
