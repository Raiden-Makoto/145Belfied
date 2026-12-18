# Prepared ligand ensemble

Prepared and independently checked **32 new inputs plus 12 historical controls** for six unique shortlisted adducts (candidate groups 6/39, 12 and 53; both stereoisomers). No docking was executed in this phase.

## Coverage

| Product | Amide assignment orbits | New inputs | Sampled core clusters |
|---|---:|---:|---:|
| candidate_006_site_01_stereo_01 | 2 | 4 | 13 |
| candidate_006_site_01_stereo_02 | 2 | 4 | 12 |
| candidate_012_site_01_stereo_01 | 2 | 4 | 14 |
| candidate_012_site_01_stereo_02 | 2 | 4 | 14 |
| candidate_053_site_01_stereo_01 | 4 | 8 | 19 |
| candidate_053_site_01_stereo_02 | 4 | 8 | 23 |

Amide states are reduced by joint molecular symmetry, preserving coupled branch exchanges. Secondary amides remain trans; all carbonyl–N amide bonds are rigid in the docking inputs. Eight ETKDG seeds per assignment and reminimized historical geometries supply the finite pool. [RDKit conformer methods](https://www.rdkit.org/docs/Cookbook.html) and [Meeko preparation options](https://meeko.readthedocs.io/en/develop/lig_cli_options.html) describe the underlying methods.

All 16 assignment panels retain two representatives and truncate additional sampled core clusters. This is a pilot panel, not exhaustive conformer coverage. Three attempts were rejected: two unconverged minimizations and one severe intraligand overlap. Historical inputs remain unchanged and available even where the new panel does not closely cover their core geometry. Per-assignment counts and historical coverage distances are in `ensemble.json`.

The 0.15 Å core comparison fits the local ring/amide core with symmetry correction. It measures preparation diversity, not docking pose accuracy in the receptor frame. MMFF94 singlepoint energies filter geometries only within each assignment (10 kcal/mol window); they do not rank compounds or estimate binding or state populations. Other frozen geometry can vary, so the comparison will not isolate a single causal degree of freedom.

## Validation and planned comparison

All 44 inputs passed file provenance, molecular graph and 3D stereochemistry, amide assignment/planarity, trans-secondary-amide, fixed Cys CA/CB anchor, rigid-amide and Meeko graph roundtrip checks. Every assignment is represented. Candidate 6/39 provenance aliases are retained rather than counted as independent products.

**225 planned jobs / 3,250 searches:** 100 searches per product per seed across five fresh seeds (3,000), plus 50 native-reference searches per seed (250). Product budgets are divided equally by amide assignment, then among its input members; integer remainders rotate by seed. The original validated receptor, grids and scoring/search limits must remain shared.

[Input manifest](ensemble.json) · [Input index](member_index.csv) · [Docking plan](docking_plan.csv) · [Validation](validation.json)

**Next step: execute the balanced ensemble docking comparison against 9BC2 alongside the native control, then assess cross-seed pose consistency before prioritizing candidates.**
