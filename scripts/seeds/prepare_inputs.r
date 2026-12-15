# Run from the project root. Reuse a selection made in this R session;
# otherwise, select six compounds first.
if (!exists("selected_seeds") || !exists("selection_seed")) {
  source("scripts/seeds/select_seed.r")
}

if (nrow(selected_seeds) != 6L) {
  stop("Expected six selected seed compounds.")
}

seed_columns <- c(
  "molecule_chembl_id", "canonical_smiles", "activity_id",
  "standard_type", "standard_relation", "standard_value", "standard_units",
  "assay_chembl_id", "assay_description", "target_chembl_id",
  "document_chembl_id", "document_journal", "document_year"
)

selection_time <- Sys.time()
dir.create("runs", showWarnings = FALSE)
run_prefix <- file.path(
  "runs", format(selection_time, "%Y-%m-%d_%H-%M-%OS6Z", tz = "UTC")
)
run_dir <- run_prefix
suffix <- 0L
while (!dir.create(run_dir, showWarnings = FALSE)) {
  if (!dir.exists(run_dir)) {
    stop("Could not create run directory: ", run_dir)
  }
  suffix <- suffix + 1L
  run_dir <- paste0(run_prefix, "_", suffix)
}

write.csv(
  selected_seeds[, seed_columns],
  file.path(run_dir, "seeds.csv"),
  row.names = FALSE,
  na = ""
)

# Preserve nested database fields and R column types without conversion.
saveRDS(selected_seeds, file.path(run_dir, "seeds.rds"))

# One SMILES per line, in the same order as seeds.csv; no header or IDs.
writeLines(selected_seeds$canonical_smiles, file.path(run_dir, "seeds.smi"))

writeLines(
  c(
    paste("selection_seed:", selection_seed),
    paste("saved_at_utc:", format(selection_time, "%Y-%m-%dT%H:%M:%OS6Z", tz = "UTC")),
    "source_database: celiac.duckdb",
    "source_table: tg2_measurements",
    "candidate_order: activity_id",
    paste("selected_count:", nrow(selected_seeds)),
    paste("rng_kind:", paste(RNGkind(), collapse = ", ")),
    paste("r_version:", getRversion())
  ),
  file.path(run_dir, "selection.txt")
)

message("Saved seed inputs to: ", run_dir)

source("scripts/generation/prepare_sampling.r", local = TRUE)
prepare_sampling(run_dir)
