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
  cat("Verified original coordinates, complete inhibitor, missing-structure reports, covalent link, and isolated connectivity.\n")
}, finally = unlink(scratch, recursive = TRUE))
