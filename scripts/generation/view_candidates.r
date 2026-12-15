# Run from the project root. The data stays available as generated_candidates.
con <- DBI::dbConnect(
  duckdb::duckdb(shared_home = FALSE), dbdir = "celiac.duckdb", read_only = TRUE
)

generated_candidates <- tryCatch(
  DBI::dbGetQuery(con, "
    SELECT *
    FROM generated_candidates
    ORDER BY run_id, candidate_index
  "),
  finally = DBI::dbDisconnect(con, shutdown = TRUE)
)

message("Loaded ", nrow(generated_candidates), " generated candidates.")

if (interactive()) {
  View(generated_candidates)
} else {
  print(generated_candidates)
}
