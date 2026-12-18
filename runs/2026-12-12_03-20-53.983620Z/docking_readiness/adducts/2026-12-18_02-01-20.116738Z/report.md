# Candidate Michael-adduct preparation

**Completed preparation, no candidate docking performed.** All products remain unapproved chemistry hypotheses.

| Route | Candidates | Product variants |
| --- | ---: | ---: |
| Checked 3D inputs; pending chemistry review | 25 | 32 |
| Product hypotheses held for review | 14 | 17 |
| Separate reactivity/binding-mode review | 15 | — |

`adduct_review.csv` contains all 54 candidates. `product_hypotheses.sdf` contains the 49 mono-adduct hypotheses, including held products as 2D records. Each variant directory contains its atom mapping and provenance; prepared variants also contain `docking_input/adduct_start.sdf` and `adduct_flex.pdbqt`. Site indices and parent indices are zero-based; atom-map numbers are one-based.

## Chemistry and checks

The modeled thiol-Michael addition reduces the activated C=C to a single bond, attaches cysteine sulfur at beta, and adds hydrogen at alpha. The neutral keto thioether is a structural hypothesis; reaction rate, reversibility, and actual TG2 binding are not established. [Reaction-chemistry background](https://pmc.ncbi.nlm.nih.gov/articles/PMC5308545/).

Existing specified configurations are retained. Newly created stereocenters are enumerated without assigning unspecified parent centers. Multiple sites produce separate mono-adducts, never an automatic double attachment. Input protonation and tautomer states are retained, rather than claimed to represent a selected pH. The two-carbon cysteine cap is the validated CA/CB/SG tether model, not a free cysteine metabolite.

The 32 prepared inputs use independent ETKDG embeddings, MMFF minimization with CA/CB fixed to observed protein anchors, planar amides, and Meeko tether preparation. Actual stereocenters, unique tether selection, chemical graph reconstruction, and rigid amides pass checks. Symmetric cage atoms are not treated as new stereocenters merely because tracking labels or reconstructed 3D tags distinguish them. Native ligand coordinates are not used for the starts.

## Held candidates

| Candidate | Review reason |
| --- | --- |
| 4 | Unspecified starting stereochemistry |
| 7 | Unspecified starting stereochemistry |
| 9 | Multiple possible reaction sites; Non-amide acceptor; reference transfer needs review |
| 13 | Unspecified starting stereochemistry |
| 18 | Unspecified starting stereochemistry |
| 19 | Unspecified starting stereochemistry |
| 23 | Unspecified starting stereochemistry |
| 24 | Non-amide acceptor; reference transfer needs review |
| 25 | Unspecified starting stereochemistry |
| 34 | Unspecified starting stereochemistry |
| 35 | Unspecified starting stereochemistry |
| 36 | Unspecified starting stereochemistry |
| 40 | Unspecified starting stereochemistry |
| 46 | Unspecified starting stereochemistry |

Existing screening flags and assay identifiers remain attached to each record. Held status does not exclude a compound or assert inactivity. Review the CSV/product structures before chemistry approval or docking.

## Validation and provenance

Nine reaction tests and four saved-artifact checks passed, including atom balance, reaction-site separation, stereo preservation/enumeration, symmetric-cage regression, all 54 retained candidate IDs, product hashes, actual Meeko roundtrip, and protein-anchor coordinates. The preparation manifest records source/configuration/reference hashes and output hashes; raw tool logs are ignored by Git.

Earlier attempts remain local audit artifacts: one was stopped after tracking labels created false cage stereocenters; a second completed with failed stereo-comparison checks caused by non-stereogenic cage tags during reconstruction. Neither supplies accepted 3D inputs. The completed run above uses corrected handling and passed artifact checks.
