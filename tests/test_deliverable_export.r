# Integration check against a temporary DuckDB copy and output directory.
# Rscript tests/test_deliverable_export.r
source("scripts/docking/export_deliverable.r")

scratch <- tempfile("deliverable-integration-")
dir.create(scratch)
db_path <- file.path(scratch, "test.duckdb")
out_dir <- file.path(scratch, "out")
file.copy("celiac.duckdb", db_path)
active_before <- readLines("runs/active_deliverable.json", warn = FALSE)

tryCatch({
  con <- DBI::dbConnect(duckdb::duckdb(shared_home = FALSE), dbdir = db_path, read_only = TRUE)
  orig_meas <- DBI::dbGetQuery(con, "SELECT * FROM tg2_measurements ORDER BY activity_id")
  orig_gen <- DBI::dbGetQuery(con, "SELECT * FROM generated_candidates ORDER BY run_id, candidate_index")
  orig_filt <- DBI::dbGetQuery(con, "SELECT * FROM candidate_filters ORDER BY run_id, candidate_index")
  orig_scr <- DBI::dbGetQuery(con, "SELECT * FROM screening_candidates ORDER BY run_id, candidate_index")
  DBI::dbDisconnect(con, shutdown = TRUE)

  first <- export_deliverable(config_path = "runs/deliverable.toml", output_dir = out_dir, db_path = db_path)
  second <- export_deliverable(config_path = "runs/deliverable.toml", output_dir = out_dir, db_path = db_path)
  stopifnot(
    identical(first, second),
    nrow(first) == 8L,
    sum(!is.na(first$priority)) == 3L,
    length(unique(first$product_id)) == 6L,
    length(unique(first$product_id[!is.na(first$priority)])) == 2L,
    length(readLines(file.path(out_dir, "deliverable_leads.smi"))) == 3L,
    nrow(read.csv(file.path(out_dir, "deliverable_candidates.csv"))) == 8L,
    nrow(read.csv(file.path(out_dir, "deliverable_leads.csv"))) == 3L,
    file.exists(file.path(out_dir, "report.md")),
    file.exists(file.path(out_dir, "deliverable.json")),
    identical(readLines("runs/active_deliverable.json", warn = FALSE), active_before)
  )

  con <- DBI::dbConnect(duckdb::duckdb(shared_home = FALSE), dbdir = db_path)
  stopifnot(
    identical(orig_meas, DBI::dbGetQuery(con, "SELECT * FROM tg2_measurements ORDER BY activity_id")),
    identical(orig_gen, DBI::dbGetQuery(con, "SELECT * FROM generated_candidates ORDER BY run_id, candidate_index")),
    identical(orig_filt, DBI::dbGetQuery(con, "SELECT * FROM candidate_filters ORDER BY run_id, candidate_index")),
    identical(orig_scr, DBI::dbGetQuery(con, "SELECT * FROM screening_candidates ORDER BY run_id, candidate_index")),
    DBI::dbGetQuery(con, "SELECT COUNT(*) AS n FROM docking_shortlist_evidence WHERE deliverable_id = 'deliverable_01'")$n == 8
  )

  # Confirm another deliverable_id survives refreshing deliverable_01.
  extra <- DBI::dbGetQuery(con, "SELECT * FROM docking_shortlist_evidence LIMIT 1")
  extra$deliverable_id <- "other_deliverable"
  DBI::dbAppendTable(con, "docking_shortlist_evidence", extra)
  DBI::dbDisconnect(con, shutdown = TRUE)

  export_deliverable(config_path = "runs/deliverable.toml", output_dir = out_dir, db_path = db_path)
  con <- DBI::dbConnect(duckdb::duckdb(shared_home = FALSE), dbdir = db_path, read_only = TRUE)
  stopifnot(
    DBI::dbGetQuery(con, "SELECT COUNT(*) AS n FROM docking_shortlist_evidence WHERE deliverable_id = 'deliverable_01'")$n == 8,
    DBI::dbGetQuery(con, "SELECT COUNT(*) AS n FROM docking_shortlist_evidence WHERE deliverable_id = 'other_deliverable'")$n == 1
  )
  DBI::dbDisconnect(con, shutdown = TRUE)
  cat("Verified 8 deliverable rows, 3 lead rows (2 unique leads), preserved originals, idempotency, and active pointer isolation.\n")
}, finally = unlink(scratch, recursive = TRUE))
