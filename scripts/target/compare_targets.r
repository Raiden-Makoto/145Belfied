# Compare native TG2 chain A in 3S3P and 2Q3Z without modifying either source.
# Run from the project root: Rscript scripts/target/compare_targets.r
source("scripts/common/paths.r")

read_comparison_target <- function(path, expected_id) {
  if (!file.exists(path)) stop("Missing source: ", public_path(path))
  lines <- readLines(path)
  records <- trimws(substr(lines, 1, 6))
  header <- lines[records == "HEADER"]
  if (length(header) != 1L || trimws(substr(header, 63, 66)) != expected_id ||
      sum(records == "MODEL") > 1L) stop("Unexpected structure or multiple models.")
  dbref <- lines[records == "DBREF" & substr(lines, 13, 13) == "A"]
  if (length(dbref) != 1L || trimws(substr(dbref, 34, 41)) != "P21980" ||
      as.integer(substr(dbref, 15, 18)) != as.integer(substr(dbref, 56, 60)) ||
      as.integer(substr(dbref, 21, 24)) != as.integer(substr(dbref, 63, 67))) {
    stop("Chain A must map directly to human TG2 UniProt residue numbering.")
  }
  text <- lines[records %in% c("ATOM", "HETATM")]
  atoms <- data.frame(
    serial = as.integer(substr(text, 7, 11)), record = trimws(substr(text, 1, 6)),
    atom = trimws(substr(text, 13, 16)), altloc = trimws(substr(text, 17, 17)),
    resname = trimws(substr(text, 18, 20)), chain = substr(text, 22, 22),
    resno = as.integer(substr(text, 23, 26)), insert = trimws(substr(text, 27, 27)),
    x = as.numeric(substr(text, 31, 38)), y = as.numeric(substr(text, 39, 46)),
    z = as.numeric(substr(text, 47, 54)), occupancy = as.numeric(substr(text, 55, 60)),
    element = trimws(substr(text, 77, 78)), stringsAsFactors = FALSE
  )
  if (anyNA(atoms[, c("serial", "resno", "x", "y", "z", "occupancy")]) ||
      anyDuplicated(atoms$serial)) stop("Invalid coordinate records.")
  protein <- atoms[atoms$record == "ATOM" & atoms$chain == "A" &
    atoms$resno >= 1 & atoms$resno <= 687, ]
  if (!nrow(protein) || any(nzchar(protein$insert))) {
    stop("Expected native chain A with no insertion codes.")
  }
  ca <- protein[protein$atom == "CA", ]
  ca <- ca[order(ca$resno, -ca$occupancy, ca$altloc), ]
  ca <- ca[!duplicated(ca$resno), ]
  resolution <- lines[startsWith(lines, "REMARK   2 RESOLUTION.")][1]
  list(id = expected_id, path = path, lines = lines, records = records, atoms = atoms,
    protein = protein, ca = ca, resolution = as.numeric(substr(resolution, 24, 30)),
    sequence_conflicts = lines[records == "SEQADV" & grepl("CONFLICT", lines, fixed = TRUE)])
}

# Row-vector Kabsch fit: moving %*% rotation + translation -> reference.
fit_target_coordinates <- function(moving, reference) {
  if (!is.matrix(moving) || !identical(dim(moving), dim(reference)) ||
      ncol(moving) != 3L || nrow(moving) < 3L ||
      any(!is.finite(moving)) || any(!is.finite(reference))) {
    stop("At least three paired, finite 3D coordinates are required.")
  }
  center_moving <- colMeans(moving)
  center_reference <- colMeans(reference)
  x <- sweep(moving, 2, center_moving)
  y <- sweep(reference, 2, center_reference)
  if (qr(x)$rank < 2L || qr(y)$rank < 2L) stop("Alignment points are collinear.")
  decomposition <- svd(crossprod(x, y))
  correction <- diag(c(1, 1, sign(det(decomposition$u %*% t(decomposition$v)))))
  rotation <- decomposition$u %*% correction %*% t(decomposition$v)
  translation <- center_reference - as.vector(center_moving %*% rotation)
  aligned <- sweep(moving %*% rotation, 2, translation, "+")
  list(rotation = rotation, translation = translation,
    rmsd = sqrt(mean(rowSums((aligned - reference)^2))))
}

transform_target <- function(xyz, fit) sweep(xyz %*% fit$rotation, 2, fit$translation, "+")

compare_targets <- function(
  reference_file = "tools/3S3P/3S3P.pdb",
  comparison_file = "tools/2Q3Z/2Q3Z.pdb",
  output_dir = "tools/target_comparison/3S3P_vs_2Q3Z"
) {
  reference <- read_comparison_target(reference_file, "3S3P")
  comparison <- read_comparison_target(comparison_file, "2Q3Z")
  xyz <- function(atoms) as.matrix(atoms[, c("x", "y", "z")])
  heavy <- function(atoms) !atoms$element %in% c("H", "D")
  inhibitor <- reference$atoms[reference$atoms$chain == "B" & heavy(reference$atoms), ]
  if (nrow(inhibitor) != 48L) stop("Expected the intact 3S3P chain B inhibitor.")
  nearest <- function(points) {
    d2 <- outer(rowSums(points^2), rowSums(xyz(inhibitor)^2), "+") -
      2 * tcrossprod(points, xyz(inhibitor))
    sqrt(pmax(0, apply(d2, 1, min)))
  }
  residue_distance <- function(atoms, positions) {
    selected <- heavy(atoms)
    aggregate(nearest(positions[selected, , drop = FALSE]),
      list(resno = atoms$resno[selected]), min)
  }
  ref_dist <- residue_distance(reference$protein, xyz(reference$protein))
  names(ref_dist)[2] <- "nearest_3S3P_inhibitor_angstrom"
  pairs <- merge(reference$ca, comparison$ca, by = "resno", suffixes = c("_3S3P", "_2Q3Z"))
  pairs$sequence_match <- pairs$resname_3S3P == pairs$resname_2Q3Z
  matched <- pairs[pairs$sequence_match, ]
  ref_xyz <- as.matrix(matched[, c("x_3S3P", "y_3S3P", "z_3S3P")])
  cmp_xyz <- as.matrix(matched[, c("x_2Q3Z", "y_2Q3Z", "z_2Q3Z")])
  # Fit globally, and separately on an 8-A observed-residue shell around the
  # reference inhibitor to avoid treating distant domain motion as pocket motion.
  shell <- ref_dist$resno[ref_dist$nearest_3S3P_inhibitor_angstrom <= 8]
  local <- matched$resno %in% shell
  global_fit <- fit_target_coordinates(cmp_xyz, ref_xyz)
  local_fit <- fit_target_coordinates(cmp_xyz[local, , drop = FALSE], ref_xyz[local, , drop = FALSE])
  matched$global_fit_ca_distance <- sqrt(rowSums((transform_target(cmp_xyz, global_fit) - ref_xyz)^2))
  matched$pocket_fit_ca_distance <- sqrt(rowSums((transform_target(cmp_xyz, local_fit) - ref_xyz)^2))
  matched$used_for_pocket_fit <- local
  aligned_protein <- transform_target(xyz(comparison$protein), local_fit)
  cmp_dist <- residue_distance(comparison$protein, aligned_protein)
  names(cmp_dist)[2] <- "aligned_2Q3Z_to_3S3P_inhibitor_angstrom"

  # Standard heavy-atom inventory; terminal OXT and hydrogens are optional.
  sidechains <- c(
    ALA = "CB", ARG = "CB CG CD NE CZ NH1 NH2", ASN = "CB CG OD1 ND2",
    ASP = "CB CG OD1 OD2", CYS = "CB SG", GLN = "CB CG CD OE1 NE2",
    GLU = "CB CG CD OE1 OE2", GLY = "", HIS = "CB CG ND1 CD2 CE1 NE2",
    ILE = "CB CG1 CG2 CD1", LEU = "CB CG CD1 CD2", LYS = "CB CG CD CE NZ",
    MET = "CB CG SD CE", PHE = "CB CG CD1 CD2 CE1 CE2 CZ", PRO = "CB CG CD",
    SER = "CB OG", THR = "CB OG1 CG2", TRP = "CB CG CD1 CD2 NE1 CE2 CE3 CZ2 CZ3 CH2",
    TYR = "CB CG CD1 CD2 CE1 CE2 CZ OH", VAL = "CB CG1 CG2"
  )
  inventory <- function(protein, resno) {
    atoms <- protein[protein$resno == resno, ]
    if (!nrow(atoms)) return(list(resname = NA_character_, observed = FALSE,
      missing = "whole_residue", complete = FALSE))
    residue <- unique(atoms$resname)
    if (length(residue) != 1L || !residue %in% names(sidechains)) stop("Unknown protein residue.")
    required <- strsplit(paste("N CA C O", sidechains[[residue]]), " +")[[1]]
    missing <- setdiff(required, atoms$atom)
    list(resname = residue, observed = TRUE, missing = paste(missing, collapse = ";"),
      complete = !length(missing))
  }
  residues <- data.frame(resno = seq_len(687))
  for (target in list(reference, comparison)) {
    values <- lapply(residues$resno, function(resno) inventory(target$protein, resno))
    residues[[paste0("resname_", target$id)]] <- vapply(values, `[[`, character(1), "resname")
    residues[[paste0("observed_", target$id)]] <- vapply(values, `[[`, logical(1), "observed")
    residues[[paste0("missing_atoms_", target$id)]] <- vapply(values, `[[`, character(1), "missing")
    residues[[paste0("complete_", target$id)]] <- vapply(values, `[[`, logical(1), "complete")
  }
  residues <- merge(residues, ref_dist, by = "resno", all.x = TRUE, sort = TRUE)
  residues <- merge(residues, cmp_dist, by = "resno", all.x = TRUE, sort = TRUE)
  residues <- merge(residues, matched[, c("resno", "global_fit_ca_distance", "pocket_fit_ca_distance")],
    by = "resno", all.x = TRUE, sort = TRUE)
  residues$sequence_mismatch <- residues$observed_3S3P & residues$observed_2Q3Z &
    residues$resname_3S3P != residues$resname_2Q3Z
  residues$reference_pocket <- !is.na(residues$nearest_3S3P_inhibitor_angstrom) &
    residues$nearest_3S3P_inhibitor_angstrom <= 6
  residues$comparison_near_reference_inhibitor <- !is.na(residues$aligned_2Q3Z_to_3S3P_inhibitor_angstrom) &
    residues$aligned_2Q3Z_to_3S3P_inhibitor_angstrom <= 6
  focus <- residues[residues$reference_pocket | residues$comparison_near_reference_inhibitor |
    residues$resno %in% c(267:276, 277, 335, 358), ]
  original_pocket <- residues[residues$reference_pocket, ]
  gap <- residues[residues$resno %in% 267:276, ]

  dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)
  if (!dir.exists(output_dir)) stop("Cannot create comparison output directory.")
  write.csv(residues, file.path(output_dir, "residue_comparison.csv"), row.names = FALSE, na = "")
  write.csv(focus, file.path(output_dir, "pocket_comparison.csv"), row.names = FALSE, na = "")
  write.csv(matched, file.path(output_dir, "ca_alignment.csv"), row.names = FALSE, na = "")
  # Visualization copy only: omit crystal-frame records because coordinates move.
  atom_lines <- comparison$lines[comparison$records %in% c("ATOM", "HETATM")]
  aligned_all <- transform_target(xyz(comparison$atoms), local_fit)
  for (i in seq_len(nrow(aligned_all))) {
    substr(atom_lines[i], 31, 54) <- sprintf("%8.3f%8.3f%8.3f", aligned_all[i, 1], aligned_all[i, 2], aligned_all[i, 3])
  }
  coordinate_lines <- comparison$lines[comparison$records %in% c("ATOM", "HETATM", "TER")]
  coordinate_lines[trimws(substr(coordinate_lines, 1, 6)) %in% c("ATOM", "HETATM")] <- atom_lines
  writeLines(c(comparison$lines[comparison$records == "HEADER"],
    "REMARK 900 2Q3Z SUPERPOSED ON 3S3P USING IDENTICAL POCKET C-ALPHA ATOMS.",
    "REMARK 900 COMPARISON COPY ONLY; NOT A REPAIRED OR DOCKING-READY STRUCTURE.",
    comparison$lines[comparison$records == "LINK"], coordinate_lines,
    comparison$lines[comparison$records == "CONECT"], "END"),
    file.path(output_dir, "2Q3Z_pocket_aligned.pdb"))
  report <- c(
    "TG2 reference comparison: 3S3P versus 2Q3Z",
    paste("Reference:", public_path(reference_file)), paste("Comparison:", public_path(comparison_file)),
    paste("Source MD5:", paste(unname(tools::md5sum(c(reference_file, comparison_file))), collapse = ", ")),
    paste("Resolution (A), 3S3P / 2Q3Z:", reference$resolution, "/", comparison$resolution),
    "Correspondence: native chain A, UniProt P21980, direct DBREF residue numbering.",
    "Alternate C-alpha selection: highest occupancy, then blank/A/B label order.",
    paste("Matched identical C-alpha positions:", nrow(matched)),
    paste("Global C-alpha RMSD (A):", round(global_fit$rmsd, 3)),
    paste("Pocket-fit C-alpha positions (reference observed-atom 8-A shell):", sum(local)),
    paste("Pocket-fit C-alpha RMSD (A):", round(local_fit$rmsd, 3)),
    paste("Native positions 1-687 with coordinates, 3S3P / 2Q3Z:",
      sum(residues$observed_3S3P), "/", sum(residues$observed_2Q3Z)),
    paste("Common observed positions with different residue identities:", sum(residues$sequence_mismatch)),
    paste("Reference pocket residues (observed atoms within 6 A):", nrow(original_pocket)),
    paste("Of those, complete standard heavy-atom sets in 3S3P / 2Q3Z:",
      sum(original_pocket$complete_3S3P), "/", sum(original_pocket$complete_2Q3Z)),
    paste("Sequence mismatches among those reference-pocket residues:", sum(original_pocket$sequence_mismatch)),
    paste("Residues 267-276 observed in 2Q3Z:", sum(gap$observed_2Q3Z), "of 10"),
    paste("Residues 267-276 with complete heavy-atom sets in 2Q3Z:", sum(gap$complete_2Q3Z)),
    "Missing parts of 3S3P are not filled by this script. Aligned 2Q3Z positions",
    "are evidence from a different experimental complex, not measured positions in 3S3P.",
    "Completeness counts use atom names, not electron-density quality; alternate atoms",
    "are counted as present across conformers. Side-chain rotamers still need review.",
    "2Q3Z has a different covalent inhibitor (author chain X); its own native bound",
    "pose would be the redocking reference if this receptor is selected.",
    "No automatic reference switch is made. Compare pocket coverage and geometry,",
    "review sequence conflicts and validation evidence, then choose a receptor",
    "before protonation, covalent ligand preparation, and redocking.",
    "2Q3Z SEQADV conflict records:", comparison$sequence_conflicts
  )
  writeLines(report, file.path(output_dir, "comparison.txt"))
  message("Comparison saved to: ", public_path(output_dir))
  message("Global / pocket C-alpha RMSD (A): ", round(global_fit$rmsd, 3), " / ", round(local_fit$rmsd, 3))
  invisible(list(residues = residues, pocket = focus, pairs = matched,
    global_fit = global_fit, local_fit = local_fit))
}

if (sys.nframe() == 0L) {
  if (length(commandArgs(trailingOnly = TRUE))) stop("Usage: Rscript scripts/target/compare_targets.r")
  compare_targets()
}
