# Build Deliverable #1: integrate verified shortlist/docking/His335 evidence into DuckDB
# and export a self-contained reproducible candidate bundle.
# Run from the project root:
#   Rscript scripts/docking/export_deliverable.r
source("scripts/common/paths.r")

.rel_from <- function(target, base_dir) {
  t_parts <- strsplit(normalizePath(target, winslash = "/", mustWork = FALSE), "/", fixed = TRUE)[[1]]
  b_parts <- strsplit(normalizePath(base_dir, winslash = "/", mustWork = FALSE), "/", fixed = TRUE)[[1]]
  n <- min(length(t_parts), length(b_parts))
  common <- 0L
  while (common < n && identical(t_parts[common + 1L], b_parts[common + 1L])) {
    common <- common + 1L
  }
  ups <- if (length(b_parts) > common) rep("..", length(b_parts) - common) else character(0)
  downs <- if (length(t_parts) > common) t_parts[(common + 1L):length(t_parts)] else character(0)
  paste(c(ups, downs), collapse = "/")
}

.write_report <- function(out_dir, all_df, leads_df, payload) {
  cfg <- payload$config
  run_id <- payload$run_id
  nb <- payload$native_benchmark
  hs <- payload$his335_summary

  fmt <- function(x, digits = 2) {
    ifelse(is.na(x), "", formatC(x, format = "f", digits = digits))
  }

  lead_lines <- apply(leads_df, 1L, function(row) {
    paste0(
      "| ", row[["priority"]], " | `", row[["product_id"]], "` (idx ", row[["candidate_index"]],
      if (isTRUE(as.logical(row[["is_saturated_alias"]]))) ", alias" else "", ") | ",
      row[["parent_molecule_chembl_id"]], " | ", row[["parent_standard_value"]], " ", row[["parent_standard_units"]],
      " | ", fmt(as.numeric(row[["generation_nll"]]), 2), " | ", fmt(as.numeric(row[["tanimoto"]]), 3),
      " | ", fmt(as.numeric(row[["molecular_weight"]]), 1), " / ", fmt(as.numeric(row[["clogp"]]), 2),
      " / ", row[["review_flags"]], " | ", row[["glu329_clean_top1"]], " | ", row[["his335_clean_top1"]],
      " | ", fmt(as.numeric(row[["post_docking_penalty_baseline_median_kcal_mol"]]), 2),
      " (Δ ", fmt(as.numeric(row[["paired_penalty_delta_median_kcal_mol"]]), 2), ") |"
    )
  })

  hold_df <- all_df[is.na(all_df$priority), ]
  hold_lines <- apply(hold_df, 1L, function(row) {
    paste0(
      "| `", row[["product_id"]], "` (idx ", row[["candidate_index"]], ") | ",
      row[["parent_molecule_chembl_id"]], " | ", row[["decision_role"]], " | ",
      row[["ensemble_assessment"]], " | ", row[["rationale"]], " |"
    )
  })

  lines <- c(
    paste0("# TG2Scout Deliverable #1 — Reproducible Candidate Package (`", cfg$deliverable_id, "`)"),
    "",
    paste0("Generation run: `", run_id, "` · Target: human TG2 Michael-adduct complex **`", nb$entry, "`** (native gate ", nb$result, ")."),
    "This deliverable joins `celiac.duckdb` parent assay measurements, pretrained Mol2Mol generation metrics, RDKit descriptors/flags, and verified 9BC2 docking, strain, Glu329 sensitivity, and His335 protonation sensitivity evidence in **separate columns** (no composite score; no new docking or minimization performed).",
    "",
    "## Validated leads (2 unique adducts; 3 candidate rows including 6/39 alias)",
    "",
    "| Priority | Product (candidate idx) | Parent ChEMBL | Parent Ki | Gen NLL | Tanimoto | MW / cLogP / Flags | Glu329 clean top1 (base / mm_30 / mp0) | His335 clean top1 (HIP / HID / HIE) | Post-docking MMFF penalty kcal/mol (Δ vs control) |",
    "|---:|---|---|---:|---:|---:|---|---|---|---|",
    lead_lines,
    "",
    "### Lead details, contacts, and exceptions",
    "",
    "- **Priority 1 — `candidate_006_site_01_stereo_01` (candidates 6 & 39 share the same saturated adduct; `core_02_refined`):**",
    "  - Observed-position directional H-bond: **`N5 -> Gln276 OE1`** (5/5, 5/5, 4/5 across Glu329 variants; 5/5, 5/5, 5/5 across His335 `HIP`/`HID`/`HIE`). His335 ≤4 Å contacts: 0/5.",
    "  - Exception retained: `mp0` refined seed 5101 contacts repaired Glu329 `CD`/`OE2` (penalty 32.46 kcal/mol), displacing the Gln276 target family to distinct rank 2 (+0.06 kcal/mol, penalty 15.43 kcal/mol).",
    "  - Representative baseline pose: [priority1_6_39_stereo01_core02_refined_baseline_leader.sdf](poses/priority1_6_39_stereo01_core02_refined_baseline_leader.sdf) · [orthographic view](views/priority1_6_39_baseline.png).",
    "- **Priority 2 — `candidate_053_site_01_stereo_01` (candidate 53; `core_01_refined`):**",
    "  - Clean first-ranked recovery **5/5** across all three Glu329 variants, all four frozen family references (`target_refined`, `unrefined_control`, `core01`, `shared_pooled`), and all three His335 states (`HIP`/`HID`/`HIE`), with **zero ranking exceptions or rebuilt-atom contacts**.",
    "  - Contacts: His335 ≤4 Å packing contact in 5/5 seeds (0/5 H-bond); zero observed-position N/O H-bonds detected across all docked winners.",
    "  - Representative baseline pose: [priority2_53_stereo01_core01_refined_baseline_leader.sdf](poses/priority2_53_stereo01_core01_refined_baseline_leader.sdf) · [orthographic view](views/priority2_53_baseline.png).",
    "",
    "## Held shortlist products (4 unique products; 5 candidate rows)",
    "",
    "| Product (candidate idx) | Parent ChEMBL | Decision role | Ensemble assessment | Rationale |",
    "|---|---|---|---|---|",
    hold_lines,
    "",
    "## Scope, QC, and scientific limits",
    "",
    paste0("- **His335 protonation check:** native gates `HIP` ", hs$native_gates$HIP, ", `HID` ", hs$native_gates$HID, ", `HIE` ", hs$native_gates$HIE, "; ", hs$valid_poses, "/", hs$candidate_poses, " valid overlap-free poses; ", hs$exceptions, " exceptions."),
    paste0("- **Catalog scope:** ", nrow(all_df), " candidate rows covering 6 unique shortlisted products; ", payload$other_catalog_products_count, " other initial catalog products were not reassessed in this deliverable."),
    "- **Non-comparability:** MMFF94 penalties use separate product-specific finite sampled references (`34.98 kcal/mol` for 6/39 vs `88.06 kcal/mol` for 53). They are never subtracted across compounds or added to docking scores.",
    "- **Evidence boundary:** All poses are geometry-conditional computational hypotheses on a dry, static receptor with frozen pose-derived ring/amide geometry. Biochemical TG2 gluten-deamidation assays are required to measure activity, kinetics, selectivity, or therapeutic benefit. Existing Brenk review flags reflect intentional covalent/reactive chemistry review items, not established toxicity.",
    "",
    "## Query in DuckDB",
    "",
    "```sql",
    "SELECT priority, product_id, candidate_index, parent_molecule_chembl_id,",
    "       parent_standard_value, generation_nll, glu329_clean_top1,",
    "       his335_clean_top1, post_docking_penalty_baseline_median_kcal_mol",
    "FROM portfolio_candidates",
    "ORDER BY priority NULLS LAST, product_id, candidate_index;",
    "```",
    "",
    "## Package files and upstream reports",
    "",
    "- Package: [deliverable_candidates.csv](deliverable_candidates.csv) · [deliverable_leads.csv](deliverable_leads.csv) · [deliverable_leads.smi](deliverable_leads.smi) · [deliverable.json](deliverable.json)",
    paste0(
      "- Upstream: [Active shortlist](", .rel_from(payload$source_runs$active_shortlist, out_dir),
      ") · [6/39 paired redocking](", .rel_from(file.path(payload$source_runs$paired_6_run, "report.md"), out_dir),
      ") · [53 paired redocking](", .rel_from(file.path(payload$source_runs$paired_53_run, "report.md"), out_dir),
      ") · [His335 sensitivity](", .rel_from(file.path(payload$source_runs$his335_run, "report.md"), out_dir), ")"
    ),
    ""
  )
  writeLines(lines, file.path(out_dir, "report.md"))
}

export_deliverable <- function(config_path = "runs/deliverable.toml", output_dir = NULL, db_path = NULL) {
  py_cfg_script <- paste(
    "import json, sys, tomllib",
    "print(json.dumps(tomllib.loads(open(sys.argv[1], 'rb').read().decode())))",
    sep = "; "
  )
  cfg_json <- system2("bash", c(
    "scripts/docking/run.sh", "python", "-c", shQuote(py_cfg_script), shQuote(config_path)
  ), stdout = TRUE)
  if (length(cfg_json) == 0L || !nzchar(paste(cfg_json, collapse = ""))) {
    stop("Failed to read TOML config: ", public_path(config_path))
  }
  cfg <- jsonlite::fromJSON(paste(cfg_json, collapse = "\n"), simplifyVector = TRUE)
  target_db <- if (is.null(db_path)) cfg$db_path else db_path
  is_prod_db <- identical(
    normalizePath(target_db, winslash = "/", mustWork = FALSE),
    normalizePath(cfg$db_path, winslash = "/", mustWork = FALSE)
  )

  if (is.null(output_dir)) {
    ts <- format(as.POSIXct(Sys.time(), tz = "UTC"), "%Y-%m-%d_%H-%M-%OS6Z")
    out_dir <- file.path(cfg$output_base, ts)
  } else {
    out_dir <- output_dir
  }
  dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
  out_arg <- if (grepl("^/", out_dir)) out_dir else public_path(out_dir)

  staging <- tempfile("deliverable-staging-", fileext = ".json")
  on.exit(unlink(staging), add = TRUE)
  stage_status <- system2("bash", c(
    "scripts/docking/run.sh", "python", "scripts/docking/prepare_deliverable.py",
    "--mode", "stage",
    "--config", shQuote(config_path),
    "--out-dir", shQuote(out_arg),
    "--staging", shQuote(staging)
  ))
  if (stage_status != 0L || !file.exists(staging)) {
    stop("Deliverable staging failed.")
  }
  payload <- jsonlite::fromJSON(staging, simplifyVector = TRUE)

  if (!is.null(output_dir) && file.exists(file.path(out_dir, "deliverable.json"))) {
    prev <- jsonlite::fromJSON(file.path(out_dir, "deliverable.json"), simplifyVector = TRUE)
    if (!identical(prev$input_sha256, payload$input_sha256)) {
      stop("Deliverable inputs changed; create a new timestamped deliverable directory.")
    }
  }

  r <- payload$rows
  evidence_df <- data.frame(
    deliverable_id = as.character(r$deliverable_id),
    run_id = as.character(r$run_id),
    product_id = as.character(r$product_id),
    candidate_index = as.integer(r$candidate_index),
    alias_group = as.character(r$alias_group),
    is_saturated_alias = as.logical(r$is_saturated_alias),
    priority = as.integer(r$priority),
    decision_role = as.character(r$decision_role),
    selected_panel = as.character(r$selected_panel),
    ensemble_assessment = as.character(r$ensemble_assessment),
    target_pdb = as.character(r$target_pdb),
    native_benchmark_gate = as.character(r$native_benchmark_gate),
    paired_budget_runs_per_seed = as.integer(r$paired_budget_runs_per_seed),
    glu329_clean_top1 = as.character(r$glu329_clean_top1),
    glu329_top5 = as.character(r$glu329_top5),
    his335_clean_top1 = as.character(r$his335_clean_top1),
    his335_max_abs_score_shift_kcal_mol = as.numeric(r$his335_max_abs_score_shift_kcal_mol),
    observed_hbonds = as.character(r$observed_hbonds),
    his335_contact_4a = as.character(r$his335_contact_4a),
    baseline_docking_score_median_kcal_mol = as.numeric(r$baseline_docking_score_median_kcal_mol),
    mmff_reference_energy_kcal_mol = as.numeric(r$mmff_reference_energy_kcal_mol),
    prepared_refined_penalty_kcal_mol = as.numeric(r$prepared_refined_penalty_kcal_mol),
    post_docking_penalty_baseline_median_kcal_mol = as.numeric(r$post_docking_penalty_baseline_median_kcal_mol),
    post_docking_penalty_range_kcal_mol = as.character(r$post_docking_penalty_range_kcal_mol),
    paired_penalty_delta_median_kcal_mol = as.numeric(r$paired_penalty_delta_median_kcal_mol),
    ranking_exceptions = as.character(r$ranking_exceptions),
    representative_pose_file = as.character(r$representative_pose_file),
    representative_view_file = as.character(r$representative_view_file),
    rationale = as.character(r$rationale),
    limitations = as.character(r$limitations),
    source_shortlist_sha256 = as.character(r$source_shortlist_sha256),
    source_his335_sha256 = as.character(r$source_his335_sha256),
    stringsAsFactors = FALSE
  )

  con <- DBI::dbConnect(duckdb::duckdb(shared_home = FALSE), dbdir = target_db)
  on.exit(DBI::dbDisconnect(con, shutdown = TRUE), add = TRUE)

  DBI::dbWithTransaction(con, {
    # Verify unambiguous join against existing screening_candidates and tg2_measurements.
    for (i in seq_len(nrow(evidence_df))) {
      n_match <- DBI::dbGetQuery(con, "
        SELECT COUNT(*) AS n
        FROM screening_candidates sc
        JOIN tg2_measurements m ON sc.parent_activity_id = CAST(m.activity_id AS VARCHAR)
        WHERE sc.run_id = ? AND sc.candidate_index = ?
      ", params = list(evidence_df$run_id[i], evidence_df$candidate_index[i]))$n
      if (n_match != 1L) {
        stop(
          "Expected exactly 1 screening+measurement match for ",
          evidence_df$run_id[i], " candidate ", evidence_df$candidate_index[i],
          ", found ", n_match
        )
      }
    }

    DBI::dbExecute(con, "
      CREATE TABLE IF NOT EXISTS docking_shortlist_evidence (
        deliverable_id VARCHAR NOT NULL,
        run_id VARCHAR NOT NULL,
        product_id VARCHAR NOT NULL,
        candidate_index INTEGER NOT NULL,
        alias_group VARCHAR NOT NULL,
        is_saturated_alias BOOLEAN NOT NULL,
        priority INTEGER,
        decision_role VARCHAR NOT NULL,
        selected_panel VARCHAR,
        ensemble_assessment VARCHAR NOT NULL,
        target_pdb VARCHAR NOT NULL,
        native_benchmark_gate VARCHAR NOT NULL,
        paired_budget_runs_per_seed INTEGER,
        glu329_clean_top1 VARCHAR,
        glu329_top5 VARCHAR,
        his335_clean_top1 VARCHAR,
        his335_max_abs_score_shift_kcal_mol DOUBLE,
        observed_hbonds VARCHAR,
        his335_contact_4a VARCHAR,
        baseline_docking_score_median_kcal_mol DOUBLE,
        mmff_reference_energy_kcal_mol DOUBLE,
        prepared_refined_penalty_kcal_mol DOUBLE,
        post_docking_penalty_baseline_median_kcal_mol DOUBLE,
        post_docking_penalty_range_kcal_mol VARCHAR,
        paired_penalty_delta_median_kcal_mol DOUBLE,
        ranking_exceptions VARCHAR,
        representative_pose_file VARCHAR,
        representative_view_file VARCHAR,
        rationale VARCHAR NOT NULL,
        limitations VARCHAR NOT NULL,
        source_shortlist_sha256 VARCHAR NOT NULL,
        source_his335_sha256 VARCHAR NOT NULL,
        PRIMARY KEY (deliverable_id, run_id, product_id, candidate_index)
      )
    ")
    DBI::dbExecute(con, "DELETE FROM docking_shortlist_evidence WHERE deliverable_id = ?", params = list(cfg$deliverable_id))
    DBI::dbAppendTable(con, "docking_shortlist_evidence", evidence_df)

    DBI::dbExecute(con, "
      CREATE OR REPLACE VIEW portfolio_candidates AS
      SELECT
        d.deliverable_id,
        d.priority,
        d.decision_role,
        d.product_id,
        d.run_id,
        d.candidate_index,
        d.alias_group,
        d.is_saturated_alias,
        d.selected_panel,
        d.ensemble_assessment,
        sc.canonical_smiles,
        sc.generated_smiles,
        sc.parent_molecule_chembl_id,
        sc.parent_activity_id,
        sc.parent_assay_chembl_id,
        m.document_chembl_id,
        m.target_chembl_id,
        m.standard_type AS parent_standard_type,
        m.standard_value AS parent_standard_value,
        m.standard_units AS parent_standard_units,
        sc.tanimoto,
        sc.generation_nll,
        sc.molecular_weight,
        sc.clogp,
        sc.tpsa,
        sc.hbd,
        sc.hba,
        sc.rotatable_bonds,
        sc.formal_charge,
        sc.unspecified_stereocenters,
        sc.pains_alerts,
        sc.brenk_alerts,
        sc.review_flags,
        d.target_pdb,
        d.native_benchmark_gate,
        d.paired_budget_runs_per_seed,
        d.glu329_clean_top1,
        d.glu329_top5,
        d.his335_clean_top1,
        d.his335_max_abs_score_shift_kcal_mol,
        d.observed_hbonds,
        d.his335_contact_4a,
        d.baseline_docking_score_median_kcal_mol,
        d.mmff_reference_energy_kcal_mol,
        d.prepared_refined_penalty_kcal_mol,
        d.post_docking_penalty_baseline_median_kcal_mol,
        d.post_docking_penalty_range_kcal_mol,
        d.paired_penalty_delta_median_kcal_mol,
        d.ranking_exceptions,
        d.representative_pose_file,
        d.representative_view_file,
        d.rationale,
        d.limitations,
        d.source_shortlist_sha256,
        d.source_his335_sha256
      FROM docking_shortlist_evidence d
      JOIN screening_candidates sc USING (run_id, candidate_index)
      JOIN tg2_measurements m ON sc.parent_activity_id = CAST(m.activity_id AS VARCHAR)
    ")
  })

  all_df <- DBI::dbGetQuery(con, "
    SELECT * FROM portfolio_candidates
    WHERE deliverable_id = ?
    ORDER BY priority NULLS LAST, product_id, candidate_index
  ", params = list(cfg$deliverable_id))
  leads_df <- all_df[!is.na(all_df$priority), ]
  write.csv(all_df, file.path(out_dir, "deliverable_candidates.csv"), row.names = FALSE, na = "")
  write.csv(leads_df, file.path(out_dir, "deliverable_leads.csv"), row.names = FALSE, na = "")
  writeLines(leads_df$canonical_smiles, file.path(out_dir, "deliverable_leads.smi"))
  .write_report(out_dir, all_df, leads_df, payload)

  fin_args <- c(
    "scripts/docking/run.sh", "python", "scripts/docking/prepare_deliverable.py",
    "--mode", "finalize",
    "--config", shQuote(config_path),
    "--out-dir", shQuote(out_arg),
    "--staging", shQuote(staging)
  )
  if (is_prod_db) {
    fin_args <- c(fin_args, "--pointer", shQuote(cfg$active_pointer))
  }
  fin_status <- system2("bash", fin_args)
  if (fin_status != 0L) stop("Deliverable finalization failed.")

  invisible(all_df)
}

if (sys.nframe() == 0L) {
  args <- commandArgs(trailingOnly = TRUE)
  cfg <- "runs/deliverable.toml"
  out <- NULL
  db <- NULL
  i <- 1L
  while (i <= length(args)) {
    if (args[i] == "--config" && i < length(args)) {
      cfg <- args[i + 1L]; i <- i + 2L
    } else if (args[i] == "--output" && i < length(args)) {
      out <- args[i + 1L]; i <- i + 2L
    } else if (args[i] == "--db" && i < length(args)) {
      db <- args[i + 1L]; i <- i + 2L
    } else {
      stop("Unknown argument: ", args[i])
    }
  }
  export_deliverable(config_path = cfg, output_dir = out, db_path = db)
}
