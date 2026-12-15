con <- DBI::dbConnect(duckdb::duckdb(shared_home = FALSE), dbdir = "celiac.duckdb", read_only = TRUE)
# Need to make sure there's no duplicates in chembl_id or canonical_smiles

identifiers <- DBI::dbGetQuery(con, "
  SELECT molecule_chembl_id, canonical_smiles
  FROM tg2_measurements
")

View(identifiers)  # Open the data frame in a grid

duplicate_smiles <- DBI::dbGetQuery(con, "
  SELECT canonical_smiles, COUNT(*) AS count
  FROM tg2_measurements
  WHERE canonical_smiles IS NOT NULL
  GROUP BY canonical_smiles
  HAVING COUNT(*) > 1
")

duplicate_chembl_ids <- DBI::dbGetQuery(con, "
  SELECT molecule_chembl_id, COUNT(*) AS count
  FROM tg2_measurements
  WHERE molecule_chembl_id IS NOT NULL
  GROUP BY molecule_chembl_id
  HAVING COUNT(*) > 1
")

if (nrow(duplicate_smiles) > 0 || nrow(duplicate_chembl_ids) > 0) {
  warning("There are duplicates in the data. Please check the identifiers.")
} else {
  message("No duplicates found in the data.")
}

DBI::dbDisconnect(con) # close the connection!