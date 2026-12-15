con <- DBI::dbConnect(
  duckdb::duckdb(shared_home = FALSE), dbdir = "celiac.duckdb", read_only = TRUE
)

candidates <- tryCatch(
  DBI::dbGetQuery(con, "
    SELECT *
    FROM tg2_measurements
    ORDER BY activity_id
  "),
  finally = DBI::dbDisconnect(con)
)

if (nrow(candidates) < 6) {
  stop("At least six compounds are required to select six seeds.")
}

if (anyNA(candidates$molecule_chembl_id) ||
    anyNA(candidates$canonical_smiles) ||
    any(!nzchar(trimws(candidates$molecule_chembl_id))) ||
    any(!nzchar(trimws(candidates$canonical_smiles)))) {
  stop("Every candidate must have a ChEMBL ID and SMILES.")
}

if (anyDuplicated(candidates$molecule_chembl_id) ||
    anyDuplicated(candidates$canonical_smiles)) {
  stop("Resolve duplicate ChEMBL IDs or SMILES before selecting seeds.")
}

# Initialize fresh randomness from the clock time and process ID.
set.seed(NULL)
selection_seed <- sample.int(.Machine$integer.max, 1)
set.seed(selection_seed)

# To repeat a previous selection, replace selection_seed above with its saved value.
selected_seeds <- candidates[
  sample.int(nrow(candidates), size = 6, replace = FALSE),
]

message("Random seed for this selection: ", selection_seed)
print(selected_seeds[, c(
  "molecule_chembl_id", "canonical_smiles",
  "standard_type", "standard_value", "standard_units", "assay_chembl_id"
)])

if (interactive()) {
  View(selected_seeds)
}
