# Rscript tests/test_compare_targets.r
source("scripts/target/compare_targets.r")

# Known rotation/translation must be recovered without permitting reflection.
points <- rbind(c(0, 0, 0), c(2, 0, 0), c(0, 3, 0), c(0, 0, 4), c(1, 2, 3))
rotation <- matrix(c(0, -1, 0, 1, 0, 0, 0, 0, 1), 3, byrow = TRUE)
moved <- sweep(points %*% rotation, 2, c(5, -2, 1), "+")
fit <- fit_target_coordinates(moved, points)
stopifnot(fit$rmsd < 1e-12, max(abs(transform_target(moved, fit) - points)) < 1e-12,
  abs(det(fit$rotation) - 1) < 1e-12)
mirror <- fit_target_coordinates(points %*% diag(c(-1, 1, 1)), points)
stopifnot(det(mirror$rotation) > 0.999, mirror$rmsd > 0.1)

sources <- c("tools/3S3P/3S3P.pdb", "tools/2Q3Z/2Q3Z.pdb")
checksums <- tools::md5sum(sources)
scratch <- tempfile("target-comparison-")
dir.create(scratch)
tryCatch({
  result <- compare_targets(output_dir = file.path(scratch, "comparison"))
  residues <- result$residues
  pocket <- residues[residues$reference_pocket, ]
  gap <- residues[residues$resno %in% 267:276, ]
  stopifnot(sum(residues$observed_3S3P) == 611L,
    sum(residues$observed_2Q3Z) == 655L, all(gap$complete_2Q3Z),
    all(!gap$observed_3S3P), nrow(pocket) == 24L,
    sum(pocket$complete_3S3P) == 22L, all(pocket$complete_2Q3Z),
    !any(pocket$sequence_mismatch), sum(residues$sequence_mismatch) == 5L,
    nrow(result$pairs) == 606L, result$global_fit$rmsd < 1,
    result$local_fit$rmsd < 1,
    identical(tools::md5sum(sources), checksums))
  report <- readLines(file.path(scratch, "comparison", "comparison.txt"))
  stopifnot(!any(grepl(normalizePath("."), report, fixed = TRUE)),
    !any(grepl(path.expand("~"), report, fixed = TRUE)))

  # Rigid superposition must preserve the observed covalent bond length.
  original <- read_comparison_target(sources[2], "2Q3Z")
  aligned <- readLines(file.path(scratch, "comparison", "2Q3Z_pocket_aligned.pdb"))
  atom_lines <- aligned[substr(aligned, 1, 6) %in% c("ATOM  ", "HETATM")]
  serials <- as.integer(substr(atom_lines, 7, 11))
  stopifnot(identical(serials, original$atoms$serial), !any(startsWith(aligned, "CRYST1")))
  endpoints <- with(original$atoms, which(
    (chain == "A" & resno == 277 & atom == "SG") |
    (chain == "X" & resno == 3 & atom == "CE")))
  xyz <- cbind(as.numeric(substr(atom_lines, 31, 38)),
    as.numeric(substr(atom_lines, 39, 46)), as.numeric(substr(atom_lines, 47, 54)))
  stopifnot(length(endpoints) == 2L,
    abs(sqrt(sum((xyz[endpoints[1], ] - xyz[endpoints[2], ])^2)) - 1.63) < 0.01)

  # Wrong sequence mapping must fail before any output is written.
  invalid <- file.path(scratch, "wrong-mapping.pdb")
  text <- original$lines
  index <- which(startsWith(text, "DBREF") & substr(text, 13, 13) == "A")
  substr(text[index], 34, 41) <- "P00000  "
  writeLines(text, invalid)
  error <- tryCatch(compare_targets(comparison_file = invalid,
    output_dir = file.path(scratch, "invalid")), error = conditionMessage)
  stopifnot(grepl("UniProt", error), !dir.exists(file.path(scratch, "invalid")))
  cat("Verified rigid alignment, reflection rejection, sequence mapping, pocket coverage, source preservation, and path privacy.\n")
}, finally = unlink(scratch, recursive = TRUE))
