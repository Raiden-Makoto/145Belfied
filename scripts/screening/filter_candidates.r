# Run from the project root:
# Rscript scripts/screening/filter_candidates.r runs/<timestamp>
source("scripts/common/paths.r")
filter_candidates <- function(run_dir, db_path = "celiac.duckdb") {
  if (!dir.exists(run_dir)) stop("Run directory is missing: ", public_path(run_dir))
  run_dir <- normalizePath(run_dir, mustWork = TRUE)
  run_id <- basename(run_dir)
  seed_file <- file.path(run_dir, "seeds.csv")
  if (!file.exists(seed_file)) {
    stop("Saved seed snapshot is missing: ", public_path(seed_file))
  }

  con <- DBI::dbConnect(duckdb::duckdb(shared_home = FALSE), dbdir = db_path)
  on.exit(DBI::dbDisconnect(con, shutdown = TRUE), add = TRUE)
  candidates <- DBI::dbGetQuery(
    con, "SELECT * FROM generated_candidates WHERE run_id = ? ORDER BY candidate_index",
    params = list(run_id)
  )
  if (nrow(candidates) == 0L) {
    stop("No imported candidates found for run: ", run_id)
  }
  candidates$source_file <- vapply(candidates$source_file, public_path, character(1))

  scratch <- tempfile("candidate-properties-")
  dir.create(scratch)
  on.exit(unlink(scratch, recursive = TRUE), add = TRUE)
  input_file <- file.path(scratch, "candidates.csv")
  result_file <- file.path(scratch, "properties.csv")
  write.csv(candidates[, c("candidate_index", "generated_smiles")], input_file, row.names = FALSE)
  status <- system2("conda", c(
    "run", "--no-capture-output", "-n", "celiac-reinvent", "python",
    shQuote("scripts/screening/candidate_properties.py"), shQuote(input_file),
    shQuote(seed_file), shQuote(result_file)
  ))
  if (status != 0L || !file.exists(result_file)) {
    stop("RDKit checks failed; no filter results were saved.")
  }

  # Explicit types keep empty alert columns and all-missing indices stable.
  checks <- read.csv(result_file, stringsAsFactors = FALSE, colClasses = c(
    candidate_index = "integer", canonical_smiles = "character",
    valid_structure = "logical", seed_match = "logical", eligible = "logical",
    duplicate_of_candidate_index = "integer", exclusion_reason = "character",
    molecular_weight = "numeric", clogp = "numeric", tpsa = "numeric",
    hbd = "integer", hba = "integer", rotatable_bonds = "integer",
    formal_charge = "integer", fragment_count = "integer",
    unspecified_stereocenters = "integer", pains_alerts = "character",
    brenk_alerts = "character", review_flags = "character",
    rdkit_version = "character", filter_version = "character"
  ))
  if (!identical(checks$candidate_index, as.integer(candidates$candidate_index)) ||
      anyNA(checks$eligible)) {
    stop("RDKit results do not match the imported candidates.")
  }
  checks$run_id <- run_id

  DBI::dbWithTransaction(con, {
    DBI::dbExecute(con, "
      CREATE TABLE IF NOT EXISTS candidate_filters (
        run_id VARCHAR NOT NULL,
        candidate_index INTEGER NOT NULL,
        canonical_smiles VARCHAR,
        valid_structure BOOLEAN NOT NULL,
        seed_match BOOLEAN NOT NULL,
        duplicate_of_candidate_index INTEGER,
        eligible BOOLEAN NOT NULL,
        exclusion_reason VARCHAR,
        molecular_weight DOUBLE, clogp DOUBLE, tpsa DOUBLE,
        hbd INTEGER, hba INTEGER, rotatable_bonds INTEGER,
        formal_charge INTEGER, fragment_count INTEGER,
        unspecified_stereocenters INTEGER,
        pains_alerts VARCHAR, brenk_alerts VARCHAR, review_flags VARCHAR,
        rdkit_version VARCHAR, filter_version VARCHAR,
        filtered_at TIMESTAMP DEFAULT CURRENT_TIMESTAMP,
        PRIMARY KEY (run_id, candidate_index)
      )
    ")
    DBI::dbExecute(con, "DELETE FROM candidate_filters WHERE run_id = ?", params = list(run_id))
    DBI::dbAppendTable(con, "candidate_filters", checks)
    DBI::dbExecute(con, "
      CREATE OR REPLACE VIEW screening_candidates AS
      SELECT g.*, f.* EXCLUDE (run_id, candidate_index)
      FROM generated_candidates g
      JOIN candidate_filters f USING (run_id, candidate_index)
      WHERE f.eligible
    ")
  })

  # Export full provenance plus checks, and the subset eligible for pose preparation.
  checked <- cbind(candidates, checks[, setdiff(names(checks), c("run_id", "candidate_index"))])
  screening_candidates <- checked[checked$eligible, ]
  write.csv(checked, file.path(run_dir, "candidate_checks.csv"), row.names = FALSE, na = "")
  write.csv(screening_candidates, file.path(run_dir, "screening_candidates.csv"), row.names = FALSE, na = "")
  writeLines(screening_candidates$canonical_smiles, file.path(run_dir, "screening_candidates.smi"))
  message(
    "Checked ", nrow(checked), "; eligible: ", nrow(screening_candidates),
    "; excluded: ", sum(!checked$eligible),
    "; eligible with review flags: ", sum(nzchar(screening_candidates$review_flags))
  )
  invisible(checked)
}

if (sys.nframe() == 0L) {
  args <- commandArgs(trailingOnly = TRUE)
  if (length(args) != 1L) {
    stop("Usage: Rscript scripts/screening/filter_candidates.r runs/<timestamp>")
  }
  filter_candidates(args[[1]])
}
