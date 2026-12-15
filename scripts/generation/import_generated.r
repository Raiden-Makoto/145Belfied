# Run from the project root:
# Rscript scripts/generation/import_generated.r runs/<timestamp>
source("scripts/common/paths.r")
import_generated <- function(run_dir, db_path = "celiac.duckdb") {
  if (!dir.exists(run_dir)) stop("Run directory is missing: ", public_path(run_dir))
  run_dir <- normalizePath(run_dir, mustWork = TRUE)
  run_id <- basename(run_dir)
  generated_file <- file.path(run_dir, "generated.csv")
  generated <- read.csv(generated_file, stringsAsFactors = FALSE)
  seeds <- read.csv(file.path(run_dir, "seeds.csv"), stringsAsFactors = FALSE)

  generated_columns <- c("SMILES", "SMILES_state", "Input_SMILES", "Tanimoto", "NLL")
  seed_columns <- c(
    "canonical_smiles", "molecule_chembl_id", "activity_id", "assay_chembl_id"
  )
  if (!all(generated_columns %in% names(generated)) ||
      !all(seed_columns %in% names(seeds))) {
    stop("Generated or seed CSV is missing required columns.")
  }
  if (nrow(generated) == 0L || nrow(seeds) == 0L) {
    stop("Generated and seed CSVs must contain rows.")
  }

  for (column in c("SMILES", "Input_SMILES")) {
    if (anyNA(generated[[column]]) || any(!nzchar(trimws(generated[[column]])))) {
      stop("Missing structures in generated column: ", column)
    }
  }
  for (column in seed_columns) {
    if (anyNA(seeds[[column]]) || any(!nzchar(trimws(as.character(seeds[[column]]))))) {
      stop("Missing seed data in column: ", column)
    }
  }
  if (anyDuplicated(seeds$canonical_smiles) || anyDuplicated(seeds$molecule_chembl_id)) {
    stop("Seed SMILES and ChEMBL IDs must be unique for unambiguous parent links.")
  }
  if (!is.numeric(generated$NLL) || any(!is.finite(generated$NLL)) ||
      !is.numeric(generated$Tanimoto) || any(!is.finite(generated$Tanimoto)) ||
      any(generated$Tanimoto < 0 | generated$Tanimoto > 1)) {
    stop("Expected finite NLL scores and Tanimoto similarities between zero and one.")
  }
  if (!is.numeric(generated$SMILES_state) || anyNA(generated$SMILES_state) ||
      any(generated$SMILES_state != as.integer(generated$SMILES_state))) {
    stop("SMILES_state must contain integer status codes.")
  }

  # Join to the saved seed snapshot, rather than the current measurement table.
  # Fail explicitly if model standardization changed a parent SMILES string.
  parent_index <- match(generated$Input_SMILES, seeds$canonical_smiles)
  if (anyNA(parent_index)) {
    stop("Some Input_SMILES do not exactly match the saved seeds; resolve parent links before import.")
  }

  candidates <- data.frame(
    run_id = run_id,
    candidate_index = seq_len(nrow(generated)),
    generated_smiles = generated$SMILES,
    smiles_state = as.integer(generated$SMILES_state),
    input_smiles = generated$Input_SMILES,
    parent_molecule_chembl_id = seeds$molecule_chembl_id[parent_index],
    parent_activity_id = as.character(seeds$activity_id[parent_index]),
    parent_assay_chembl_id = seeds$assay_chembl_id[parent_index],
    tanimoto = generated$Tanimoto,
    generation_nll = generated$NLL,
    source_file = public_path(generated_file),
    stringsAsFactors = FALSE
  )

  con <- DBI::dbConnect(duckdb::duckdb(shared_home = FALSE), dbdir = db_path)
  on.exit(DBI::dbDisconnect(con, shutdown = TRUE), add = TRUE)

  DBI::dbWithTransaction(con, {
    DBI::dbExecute(con, "
      CREATE TABLE IF NOT EXISTS generated_candidates (
        run_id VARCHAR NOT NULL,
        candidate_index INTEGER NOT NULL,
        generated_smiles VARCHAR NOT NULL,
        smiles_state INTEGER NOT NULL,
        input_smiles VARCHAR NOT NULL,
        parent_molecule_chembl_id VARCHAR NOT NULL,
        parent_activity_id VARCHAR NOT NULL,
        parent_assay_chembl_id VARCHAR NOT NULL,
        tanimoto DOUBLE NOT NULL,
        generation_nll DOUBLE NOT NULL,
        source_file VARCHAR NOT NULL,
        imported_at TIMESTAMP DEFAULT CURRENT_TIMESTAMP,
        PRIMARY KEY (run_id, candidate_index)
      )
    ")
    existing <- DBI::dbGetQuery(
      con, "SELECT COUNT(*) AS n FROM generated_candidates WHERE run_id = ?",
      params = list(run_id)
    )$n
    if (existing > 0) {
      stop("Run already imported: ", run_id, ". Existing rows were preserved.")
    }
    DBI::dbAppendTable(con, "generated_candidates", candidates)
  })

  message("Imported ", nrow(candidates), " candidates from ", run_id, " into ", public_path(db_path))
  invisible(nrow(candidates))
}

if (sys.nframe() == 0L) {
  args <- commandArgs(trailingOnly = TRUE)
  if (length(args) != 1L) {
    stop("Usage: Rscript scripts/generation/import_generated.r runs/<timestamp>")
  }
  import_generated(args[[1]])
}
