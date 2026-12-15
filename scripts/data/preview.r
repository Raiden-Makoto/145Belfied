con <- DBI::dbConnect(duckdb::duckdb(shared_home = FALSE), dbdir = "celiac.duckdb", read_only = TRUE)

DBI::dbListTables(con)                            # List the tables
DBI::dbListFields(con, "tg2_measurements")        # List the columns

measurements <- DBI::dbGetQuery(con, "
  SELECT molecule_chembl_id, standard_value, standard_units, canonical_smiles
  FROM tg2_measurements
")

nrow(measurements)  # Expected: 17
View(measurements)  # Open the data frame in a grid

DBI::dbDisconnect(con)