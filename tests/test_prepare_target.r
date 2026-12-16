# Rscript tests/test_prepare_target.r
source("scripts/target/prepare_target.r")

scratch <- tempfile("target-inspection-")
dir.create(scratch)
source_file <- "tools/3S3P/3S3P.pdb"
checksum <- tools::md5sum(source_file)
source_lines <- readLines(source_file)
coordinates <- function(lines) lines[substr(lines, 1, 6) %in% c("ATOM  ", "HETATM")]
original_atoms <- coordinates(source_lines)

tryCatch({
  result <- prepare_target(source_file, file.path(scratch, "inspection"))
  protein_file <- file.path(scratch, "inspection", "tg2_chain_A.pdb")
  inhibitor_file <- file.path(scratch, "inspection", "reference_inhibitor_chain_B.pdb")
  protein <- readLines(protein_file)
  inhibitor <- readLines(inhibitor_file)
  expected_protein <- original_atoms[substr(original_atoms, 22, 22) == "A" &
    substr(original_atoms, 1, 6) == "ATOM  "]
  expected_inhibitor <- original_atoms[substr(original_atoms, 22, 22) == "B"]
  stopifnot(identical(coordinates(protein), expected_protein),
    identical(coordinates(inhibitor), expected_inhibitor),
    length(expected_protein) == 4682L, length(expected_inhibitor) == 48L,
    nrow(result$missing_residues) == 83L, nrow(result$missing_atoms) == 37L,
    all(267:276 %in% result$missing_residues$resno),
    all(c("PHQ", "XW1") %in% trimws(substr(coordinates(inhibitor), 18, 20))),
    sum(result$links$cross_chain) == 1L,
    abs(result$links$coordinate_distance_angstrom[result$links$cross_chain] - 1.78) < 0.01,
    sum(result$binding_site_residues$has_deposited_missing_atoms) == 2L,
    identical(tools::md5sum(source_file), checksum))

  # No extracted connectivity may refer to an atom in the other file.
  for (extract in list(protein, inhibitor)) {
    serials <- as.integer(substr(coordinates(extract), 7, 11))
    conect <- extract[startsWith(extract, "CONECT")]
    for (line in conect) {
      ids <- as.integer(strsplit(trimws(substring(line, 7)), " +")[[1]])
      stopifnot(all(ids %in% serials))
    }
    stopifnot(!any(grepl("^LINK.*SG  CYS A 277", extract)))
    stopifnot(tail(extract, 1) == "END")
  }
  stopifnot(sum(startsWith(inhibitor, "LINK")) == 2L)

  broken <- file.path(scratch, "broken.pdb")
  writeLines(source_lines[!grepl("^LINK.*SG  CYS A 277", source_lines)], broken)
  error <- tryCatch(prepare_target(broken, file.path(scratch, "bad")), error = conditionMessage)
  stopifnot(grepl("covalent link", error), !dir.exists(file.path(scratch, "bad")))

  # The default target is now 2Q3Z, whose inhibitor uses author chain X.
  source_2q3z <- "tools/2Q3Z/2Q3Z.pdb"
  checksum_2q3z <- tools::md5sum(source_2q3z)
  active <- prepare_target(output_dir = file.path(scratch, "active"))
  source_atoms <- coordinates(readLines(source_2q3z))
  active_protein <- coordinates(readLines(file.path(scratch, "active", "tg2_chain_A.pdb")))
  active_inhibitor <- readLines(file.path(scratch, "active", "reference_inhibitor_chain_X.pdb"))
  inhibitor_atoms <- coordinates(active_inhibitor)
  stopifnot(identical(active_protein, source_atoms[substr(source_atoms, 22, 22) == "A" &
      substr(source_atoms, 1, 6) == "ATOM  "]),
    identical(inhibitor_atoms, source_atoms[substr(source_atoms, 22, 22) == "X"]),
    length(active_protein) == 5186L, length(inhibitor_atoms) == 46L,
    nrow(active$missing_residues) == 32L, nrow(active$missing_atoms) == 0L,
    !any(267:276 %in% active$missing_residues$resno),
    sum(active$links$cross_chain) == 1L,
    active$links$atom2[active$links$cross_chain] == "CE",
    active$links$resname2[active$links$cross_chain] == "ONL",
    abs(active$links$coordinate_distance_angstrom[active$links$cross_chain] - 1.63) < 0.01,
    sum(startsWith(active_inhibitor, "LINK")) == 4L,
    !any(active$binding_site_residues$has_deposited_missing_atoms),
    identical(tools::md5sum(source_2q3z), checksum_2q3z))
  serials <- as.integer(substr(inhibitor_atoms, 7, 11))
  for (line in active_inhibitor[startsWith(active_inhibitor, "CONECT")]) {
    ids <- as.integer(strsplit(trimws(substring(line, 7)), " +")[[1]])
    stopifnot(all(ids %in% serials))
  }
  report <- readLines(file.path(scratch, "active", "inspection.txt"))
  stopifnot(!any(grepl(normalizePath("."), report, fixed = TRUE)),
    any(grepl("Inhibitor chain: X", report, fixed = TRUE)))
  cat("Verified active 2Q3Z and historical 3S3P extraction, covalent links, missing-structure reports, and path privacy.\n")
}, finally = unlink(scratch, recursive = TRUE))
