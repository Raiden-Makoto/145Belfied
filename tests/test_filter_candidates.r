# Integration check against a temporary database and run directory.
# Rscript tests/test_filter_candidates.r
source("scripts/screening/filter_candidates.r")

scratch <- tempfile("filter-integration-")
dir.create(scratch)
run_id <- "2026-12-12_03-20-53.983620Z"
run_dir <- file.path(scratch, run_id)
dir.create(run_dir)
file.copy(file.path("runs", run_id, "seeds.csv"), file.path(run_dir, "seeds.csv"))
db_path <- file.path(scratch, "test.duckdb")

tryCatch({
  con <- DBI::dbConnect(duckdb::duckdb(shared_home = FALSE), dbdir = "celiac.duckdb", read_only = TRUE)
  original <- DBI::dbGetQuery(
    con, "SELECT * FROM generated_candidates WHERE run_id = ? ORDER BY candidate_index",
    params = list(run_id)
  )
  DBI::dbDisconnect(con, shutdown = TRUE)
  con <- DBI::dbConnect(duckdb::duckdb(shared_home = FALSE), dbdir = db_path)
  DBI::dbWriteTable(con, "generated_candidates", original)
  DBI::dbDisconnect(con, shutdown = TRUE)

  first <- filter_candidates(run_dir, db_path)
  second <- filter_candidates(run_dir, db_path)
  stopifnot(identical(first, second), nrow(first) == 55L,
    sum(first$eligible) == 54L, sum(first$seed_match) == 1L,
    length(readLines(file.path(run_dir, "screening_candidates.smi"))) == 54L,
    nrow(read.csv(file.path(run_dir, "candidate_checks.csv"))) == 55L)

  con <- DBI::dbConnect(duckdb::duckdb(shared_home = FALSE), dbdir = db_path)
  after <- DBI::dbGetQuery(con, "SELECT * FROM generated_candidates ORDER BY candidate_index")
  eligible <- DBI::dbGetQuery(con, "SELECT * FROM screening_candidates")
  saved <- DBI::dbGetQuery(con, "SELECT * FROM candidate_filters")
  stopifnot(identical(original, after), nrow(eligible) == 54L,
    nrow(saved) == 55L, all(!eligible$seed_match), !anyNA(saved$filtered_at))

  # A second run's results survive refreshing this run.
  other <- saved[1, ]
  other$run_id <- "other-run"
  DBI::dbAppendTable(con, "candidate_filters", other)
  DBI::dbDisconnect(con, shutdown = TRUE)
  filter_candidates(run_dir, db_path)
  con <- DBI::dbConnect(duckdb::duckdb(shared_home = FALSE), dbdir = db_path)
  stopifnot(DBI::dbGetQuery(con, "SELECT COUNT(*) AS n FROM candidate_filters")$n == 56)
  DBI::dbDisconnect(con, shutdown = TRUE)
  cat("Verified 55 preserved originals, 54 eligible structures, exports, repeat runs, and run isolation.\n")
}, finally = unlink(scratch, recursive = TRUE))
