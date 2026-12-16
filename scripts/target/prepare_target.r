# Inspect and extract the active 2Q3Z reference using base R; run from the project root:
# Rscript scripts/target/prepare_target.r
# These are bound-state coordinate extracts, not docking-ready molecules.
source("scripts/common/paths.r")
prepare_target <- function(
  pdb_file = "tools/2Q3Z/2Q3Z.pdb",
  output_dir = NULL
) {
  if (!file.exists(pdb_file)) stop("Source PDB is missing: ", public_path(pdb_file))
  pdb_file <- normalizePath(pdb_file, mustWork = TRUE)
  lines <- readLines(pdb_file)
  record <- trimws(substr(lines, 1, 6))
  if (sum(record == "HEADER") != 1L || sum(record == "MODEL") > 1L) {
    stop("Expected a supported single-model TG2 PDB structure.")
  }
  target_id <- trimws(substr(lines[record == "HEADER"], 63, 66))
  profiles <- list(
    `2Q3Z` = list(chain = "X", residues = c("ACE", "PRO", "ONL", "LEU", "PRO", "PHE", "NH2"),
      linked_residue = "ONL", linked_resno = 3L, linked_atom = "CE"),
    `3S3P` = list(chain = "B", residues = c("PHQ", "XW1", "GLN", "PRO", "LEU"),
      linked_residue = "XW1", linked_resno = 2L, linked_atom = "C15")
  )
  profile <- profiles[[target_id]]
  if (is.null(profile)) stop("Supported structures are 2Q3Z and the historical 3S3P reference.")
  if (is.null(output_dir)) output_dir <- file.path(dirname(pdb_file), "inspection")

  atom_lines <- lines[record %in% c("ATOM", "HETATM")]
  atoms <- data.frame(
    record = trimws(substr(atom_lines, 1, 6)),
    serial = as.integer(substr(atom_lines, 7, 11)),
    atom = trimws(substr(atom_lines, 13, 16)),
    altloc = trimws(substr(atom_lines, 17, 17)),
    resname = trimws(substr(atom_lines, 18, 20)),
    chain = substr(atom_lines, 22, 22),
    resno = as.integer(substr(atom_lines, 23, 26)),
    insert = trimws(substr(atom_lines, 27, 27)),
    x = as.numeric(substr(atom_lines, 31, 38)),
    y = as.numeric(substr(atom_lines, 39, 46)),
    z = as.numeric(substr(atom_lines, 47, 54)),
    occupancy = as.numeric(substr(atom_lines, 55, 60)),
    element = trimws(substr(atom_lines, 77, 78)),
    stringsAsFactors = FALSE
  )
  if (nrow(atoms) == 0L || anyDuplicated(atoms$serial) ||
      anyNA(atoms[, c("serial", "resno", "x", "y", "z")])) {
    stop("Invalid or ambiguous coordinate records.")
  }
  protein <- atoms$chain == "A" & atoms$record == "ATOM"
  inhibitor <- atoms$chain == profile$chain
  inhibitor_residues <- unique(atoms[inhibitor, c("resno", "insert", "resname")])
  inhibitor_residues <- inhibitor_residues[order(inhibitor_residues$resno), ]
  if (!any(protein) || !identical(inhibitor_residues$resname, profile$residues) ||
      !identical(inhibitor_residues$resno, seq_along(profile$residues)) ||
      any(nzchar(inhibitor_residues$insert))) {
    stop("Expected TG2 chain A and the complete reference inhibitor for ", target_id, ".")
  }

  # Parse wwPDB REMARK 465/470 tables; headers are excluded by residue numbering.
  missing_table <- function(number) {
    text <- lines[startsWith(lines, paste0("REMARK ", number))]
    first_number_column <- if (number == 465) 22L else 21L
    last_number_column <- if (number == 465) 26L else 24L
    numbers <- suppressWarnings(as.integer(substr(text, first_number_column, last_number_column)))
    keep <- !is.na(numbers) & grepl("^[A-Z0-9]{3}$", substr(text, 16, 18))
    result <- data.frame(
      resname = trimws(substr(text[keep], 16, 18)),
      chain = substr(text[keep], 20, 20), resno = numbers[keep],
      insert = trimws(substr(text[keep], last_number_column + 1L, last_number_column + 1L)),
      stringsAsFactors = FALSE
    )
    if (number == 470) {
      result$missing_atoms <- trimws(substr(text[keep], 26, 80))
    }
    result
  }
  missing_residues <- missing_table(465)
  missing_atoms <- missing_table(470)

  link_lines <- lines[record == "LINK"]
  links <- data.frame(
    atom1 = trimws(substr(link_lines, 13, 16)),
    altloc1 = trimws(substr(link_lines, 17, 17)),
    resname1 = trimws(substr(link_lines, 18, 20)),
    chain1 = substr(link_lines, 22, 22),
    resno1 = as.integer(substr(link_lines, 23, 26)),
    insert1 = trimws(substr(link_lines, 27, 27)),
    atom2 = trimws(substr(link_lines, 43, 46)),
    altloc2 = trimws(substr(link_lines, 47, 47)),
    resname2 = trimws(substr(link_lines, 48, 50)),
    chain2 = substr(link_lines, 52, 52),
    resno2 = as.integer(substr(link_lines, 53, 56)),
    insert2 = trimws(substr(link_lines, 57, 57)),
    symmetry1 = trimws(substr(link_lines, 60, 65)),
    symmetry2 = trimws(substr(link_lines, 67, 72)),
    deposited_distance_angstrom = as.numeric(substr(link_lines, 74, 78)),
    stringsAsFactors = FALSE
  )
  expected <- with(links, chain1 == "A" & resno1 == 277L & atom1 == "SG" &
    resname1 == "CYS" & chain2 == profile$chain & resname2 == profile$linked_residue &
    resno2 == profile$linked_resno & atom2 == profile$linked_atom)
  if (sum(expected) != 1L) {
    stop("Expected the deposited Cys277 SG--", profile$linked_residue, " ",
      profile$linked_atom, " covalent link.")
  }
  endpoint <- function(link, side) {
    index <- which(atoms$chain == link[[paste0("chain", side)]] &
      atoms$resno == link[[paste0("resno", side)]] &
      atoms$resname == link[[paste0("resname", side)]] &
      atoms$insert == link[[paste0("insert", side)]] &
      atoms$altloc == link[[paste0("altloc", side)]] &
      atoms$atom == link[[paste0("atom", side)]])
    if (length(index) != 1L) stop("Cannot uniquely locate a LINK endpoint.")
    index
  }
  link_atom1 <- link_atom2 <- integer(nrow(links))
  for (i in seq_len(nrow(links))) {
    link_atom1[i] <- endpoint(links[i, ], 1)
    link_atom2[i] <- endpoint(links[i, ], 2)
  }
  xyz <- as.matrix(atoms[, c("x", "y", "z")])
  links$coordinate_distance_angstrom <- sqrt(rowSums(
    (xyz[link_atom1, , drop = FALSE] - xyz[link_atom2, , drop = FALSE])^2
  ))
  links$cross_chain <- links$chain1 != links$chain2

  residue_key <- function(x) paste(x$chain, x$resno, x$insert, sep = ":")
  inventory <- aggregate(
    list(atom_count = rep(1L, nrow(atoms))),
    atoms[, c("record", "chain", "resname")], sum
  )
  inventory$residue_count <- inventory$alternate_location_atoms <- integer(nrow(inventory))
  for (i in seq_len(nrow(inventory))) {
    selected <- atoms$record == inventory$record[i] &
      atoms$chain == inventory$chain[i] & atoms$resname == inventory$resname[i]
    inventory$residue_count[i] <- length(unique(residue_key(atoms[selected, ])))
    inventory$alternate_location_atoms[i] <- sum(nzchar(atoms$altloc[selected]))
  }

  # Distances refer only to observed atoms, never to unmodeled coordinates.
  protein_heavy <- protein & !atoms$element %in% c("H", "D")
  inhibitor_heavy <- inhibitor & !atoms$element %in% c("H", "D")
  distances_squared <- outer(rowSums(xyz[protein_heavy, , drop = FALSE]^2),
    rowSums(xyz[inhibitor_heavy, , drop = FALSE]^2), "+") -
    2 * tcrossprod(xyz[protein_heavy, , drop = FALSE], xyz[inhibitor_heavy, , drop = FALSE])
  observed <- atoms[protein_heavy, c("chain", "resname", "resno", "insert")]
  observed$nearest_inhibitor_angstrom <- sqrt(pmax(0, apply(distances_squared, 1, min)))
  contacts <- aggregate(observed$nearest_inhibitor_angstrom,
    observed[, c("chain", "resname", "resno", "insert")], min)
  names(contacts)[5] <- "nearest_inhibitor_angstrom"
  contacts <- contacts[contacts$nearest_inhibitor_angstrom <= 6, ]
  contacts <- contacts[order(contacts$nearest_inhibitor_angstrom), ]
  contacts$has_deposited_missing_atoms <- residue_key(contacts) %in% residue_key(missing_atoms)

  dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)
  if (!dir.exists(output_dir)) stop("Cannot create output directory: ", public_path(output_dir))
  if (dirname(normalizePath(pdb_file)) == normalizePath(output_dir)) {
    stop("Use a separate output directory to preserve the deposited files.")
  }
  write_extract <- function(selected, filename, label) {
    serials <- atoms$serial[selected]
    internal_links <- selected[link_atom1] & selected[link_atom2]
    conect <- character()
    for (line in lines[record == "CONECT"]) {
      starts <- seq(7L, 77L, by = 5L)
      ids <- suppressWarnings(as.integer(substring(line, starts, starts + 4L)))
      ids <- ids[!is.na(ids)]
      if (length(ids) < 2L || !ids[1] %in% serials) next
      bonded <- ids[-1][ids[-1] %in% serials]
      if (length(bonded)) {
        conect <- c(conect, paste0("CONECT", paste(sprintf("%5d", c(ids[1], bonded)), collapse = "")))
      }
    }
    writeLines(c(
      lines[record == "HEADER"],
      paste("REMARK 900", label),
      "REMARK 900 BOUND-STATE EXTRACT; ORIGINAL COORDINATES AND SERIALS RETAINED.",
      "REMARK 900 NOT PROTONATED, REPAIRED, OR CHEMICALLY RESTORED FOR DOCKING.",
      "REMARK 900 CROSS-CHAIN COVALENT LINK RECORDED IN links.csv AND ORIGINAL PDB.",
      link_lines[internal_links], atom_lines[selected], "TER", conect, "END"
    ), file.path(output_dir, filename))
  }
  write_extract(protein, "tg2_chain_A.pdb", "TG2 CHAIN A; WATERS AND SULFATES EXCLUDED FROM THIS EXTRACT.")
  write_extract(inhibitor, paste0("reference_inhibitor_chain_", profile$chain, ".pdb"),
    paste0("COMPLETE INHIBITOR CHAIN ", profile$chain, "; BOUND ADDUCT GEOMETRY."))
  tables <- list(atom_inventory = inventory, missing_residues = missing_residues,
    missing_atoms = missing_atoms, links = links, binding_site_residues = contacts)
  for (name in names(tables)) {
    write.csv(tables[[name]], file.path(output_dir, paste0(name, ".csv")), row.names = FALSE, na = "")
  }

  nearby_sequence_gaps <- missing_residues[missing_residues$chain == "A" &
    abs(missing_residues$resno - 277L) <= 15L, ]
  report <- c(
    paste(target_id, "inspection and coordinate extraction"),
    paste("Source:", public_path(pdb_file)), paste("Source MD5:", unname(tools::md5sum(pdb_file))),
    "Status: structure review required; extracts are not docking-ready.",
    paste("TG2 coordinate records:", sum(protein)),
    paste("Inhibitor coordinate records:", sum(inhibitor)),
    paste("Inhibitor chain:", profile$chain),
    paste("Unselected water/sulfate/other coordinate records:", sum(!protein & !inhibitor)),
    paste("Missing residues reported by depositor:", nrow(missing_residues)),
    paste("Residues with missing atoms reported by depositor:", nrow(missing_atoms)),
    paste("Alternate-location atom records retained:", sum(nzchar(atoms$altloc))),
    paste("Protein residues with observed heavy atoms within 6 A of inhibitor:", nrow(contacts)),
    paste("Of those residues, entries with deposited missing atoms:", sum(contacts$has_deposited_missing_atoms)),
    paste("Cys277 SG--", profile$linked_residue, profile$linked_atom, "coordinate distance (A):",
      round(links$coordinate_distance_angstrom[expected], 3)),
    paste("Missing residue numbers within 15 sequence positions of Cys277:",
      if (nrow(nearby_sequence_gaps)) paste(nearby_sequence_gaps$resno, collapse = ", ") else "none"),
    "Sequence proximity does not establish the spatial position of a missing residue.",
    "Alternate locations are preserved for inspection, not selected for docking.",
    "Waters and sulfates remain available in the original file for later review.",
    "The separated inhibitor retains bound-adduct chemistry; it is not a free-ligand model.",
    paste("Removing chain", profile$chain, "does not restore the protein's protonation or Cys277 chemistry."),
    paste("Deposited sequence conflict records:", sum(startsWith(lines, "SEQADV") & grepl("CONFLICT", lines))),
    "Next: review remaining gaps, alternate conformers, and sequence conflicts,",
    "then prepare protonation and covalent chemistry for native-inhibitor redocking."
  )
  writeLines(report, file.path(output_dir, "inspection.txt"))
  message("Extracted TG2 and reference inhibitor into: ", public_path(output_dir))
  message("Structure review required: ", nrow(missing_residues), " missing residues; ",
    nrow(missing_atoms), " residues with missing atoms. See inspection.txt.")
  invisible(c(tables, list(atoms = atoms, output_dir = output_dir)))
}

if (sys.nframe() == 0L) {
  args <- commandArgs(trailingOnly = TRUE)
  if (length(args) != 0L) stop("Usage: Rscript scripts/target/prepare_target.r")
  prepare_target()
}
