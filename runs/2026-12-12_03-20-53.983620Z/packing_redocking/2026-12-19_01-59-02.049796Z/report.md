# Fresh-seed redocking of the 53 stereo 01 refined/control pair

Executed **2250 searches** from a predeclared maximum of 2,250: 750 native-control searches and up to 1,500 paired candidate searches. The two chemically identical inputs differ in their fixed geometry, and share candidate-53 stereo 01 core 01 provenance (`candidate_053_site_01_stereo_01__core_01__baseline__seed_1511__window_0.5__pocket_no_contact`). Receptor grids, protonation, score and search limits remain unchanged. No hydrogen-bond contact is required as a gate.

| Receptor | Native top-five / first-ranked recovery | Gate |
|---|---|---|
| baseline | 5/5 / 5/5 | passed |
| mm_30 | 5/5 / 5/5 | passed |
| mp0 | 5/5 / 5/5 | passed |

Candidate QC: 1500/1500 chemistry/geometry valid; 1500/1500 also pass the existing severe-overlap screen.

## Primary target-family recovery and post-docking MMFF strain

| Receptor | Input | Target top1 / top5 seeds | Clean top1 seeds | Any clean raw target seeds | Winner MMFF penalty median [range], kcal/mol | Target-witness penalty median [range], kcal/mol |
|---|---|---|---:|---:|---|---|
| baseline | refined | 5/5 / 5/5 | 5/5 | 5/5 | 20.2 [20.1–20.4] | 20.2 [20.1–20.4] |
| baseline | unrefined | 5/5 / 5/5 | 5/5 | 5/5 | 25.4 [25.4–25.6] | 25.4 [25.4–25.6] |
| mm_30 | refined | 5/5 / 5/5 | 5/5 | 5/5 | 20.2 [20.1–20.5] | 20.2 [20.1–20.5] |
| mm_30 | unrefined | 5/5 / 5/5 | 5/5 | 5/5 | 25.4 [25.2–25.6] | 25.4 [25.2–25.6] |
| mp0 | refined | 5/5 / 5/5 | 5/5 | 5/5 | 20.2 [19.9–20.7] | 20.2 [19.9–20.7] |
| mp0 | unrefined | 5/5 / 5/5 | 5/5 | 5/5 | 25.4 [25.2–25.5] | 25.4 [25.2–25.5] |

## Reference-definition sensitivity (ligand-heavy RMSD < 2 Å, fixed frame)

| Receptor | Input | Unrefined control top1 / top5 | Core-01 baseline leader top1 / top5 | Shared pooled baseline leader top1 / top5 |
|---|---|---|---|---|
| baseline | refined | 5/5 / 5/5 | 5/5 / 5/5 | 5/5 / 5/5 |
| baseline | unrefined | 5/5 / 5/5 | 5/5 / 5/5 | 5/5 / 5/5 |
| mm_30 | refined | 5/5 / 5/5 | 5/5 / 5/5 | 5/5 / 5/5 |
| mm_30 | unrefined | 5/5 / 5/5 | 5/5 / 5/5 | 5/5 / 5/5 |
| mp0 | refined | 5/5 / 5/5 | 5/5 / 5/5 | 5/5 / 5/5 |
| mp0 | unrefined | 5/5 / 5/5 | 5/5 / 5/5 | 5/5 / 5/5 |

## Interpretation

Both prepared geometries recover the modeled packing family in at least 4/5 clean first-ranked poses under every qualified receptor. Re-preparation and fresh stochastic search therefore retain this family within the tested frozen geometries. This does not establish a candidate experimental pose or binding affinity.

Across the matched seed/receptor winner pairs, the refined-minus-control MMFF penalty difference has median **-5.19 kcal/mol** (range -5.61 to -4.50); negative values favor lower intrinsic deformation for the refined input. This describes the finite matched comparison, without treating receptor variants as independent biological replicates.

Across matched target-family witness pairs, the refined-minus-control MMFF penalty difference has median **-5.19 kcal/mol** (range -5.61 to -4.50).

The prepared refined penalty was **16.22 kcal/mol** versus **25.56 kcal/mol** for the matched unrefined control (frozen sampled reference `88.06 kcal/mol`). Post-docking penalties must be compared with those starting values: preservation of the family alone does not mean that the full local-refinement strain reduction survived. This product-specific reference cannot be subtracted against candidate 6/39's separate reference (`34.98 kcal/mol`) to compare affinity.

## Posthoc polar-H contact observations (not a gate)

- No observed-position geometric N/O hydrogen-bond candidates were detected across rank-1 winners.

Hydrogen-bond geometry (D–A ≤3.5 Å, H–A ≤2.6 Å, D–H–A ≥120°) uses actual docked polar H coordinates and unchanged prepared receptor donors/acceptors. These are posthoc observations only; they were never required for qualification or classification.

## Preparation and recovery definition

- **refined**: maximum receptor-frame preparation error 0.0012 Å (proper rigid-body frame restoration applied (internal fit error 0.0007 Å)); prepared H-optimized MMFF penalty 16.22 kcal/mol; preserved amide orbit [0, 0, 0]; observed H-bond candidates 1.
- **unrefined**: maximum receptor-frame preparation error 0.0010 Å (proper rigid-body frame restoration applied (internal fit error 0.0008 Å)); prepared H-optimized MMFF penalty 25.56 kcal/mol; preserved amide orbit [0, 0, 0]; observed H-bond candidates 0.

Unique Cys277 tether identity, true graph/stereochemistry, rigid amides, amide orbit, cap anchors, covalent bond length, full coordinate-frame preservation and zero severe full-pocket/Cys277 overlaps were verified. Prepared `adduct_flex.pdbqt` files are identical outside XYZ coordinates. Preparation-only contact helper score slots were discarded and are not docking scores.

Each input receives 50 searches per seed for five fresh paired seeds under every native-qualified receptor. This is ordinary stochastic torsion search, without loading a prior population or adding contact/position restraints. Frozen rings, bond geometry and amide states remain pose-derived: this tests recovery conditional on those geometries, not independent molecular-geometry generation. [AutoDock-GPU options](https://github.com/ccsb-scripps/AutoDock-GPU/blob/develop/README.md).

The primary common modeled-family reference is the checked refined SDF (`target_refined`). Recovery against the unrefined control SDF, the core-01 baseline leader, and the shared pooled baseline leader is tabulated as explicit sensitivity checks. All comparisons use symmetry-aware ligand-heavy-atom RMSD below 2 Å in the fixed receptor frame without fitting. Native controls retain the original ≥4/5 top-five, ≤2 Å gate; failed receptors are excluded without replacement.

## Intrinsic-energy follow-up

Post-docking strain is measured by regenerating/optimizing hydrogens while fixing every docked heavy atom, with the same MMFF94 constant-dielectric capped-adduct model and fixed sampled reference used before refinement (`88.06 kcal/mol`). No post-docking heavy-atom relaxation improves these diagnostic energies. Top-five representatives and raw target-family witnesses are included. Winner penalties and recovered-family penalties are kept separate when a competing family wins. MMFF energies are never added to docking scores.

[Case recovery](case_summary.csv) · [Paired seeds](paired_seed_comparison.csv) · [All pose QC](pose_metrics.csv) · [Post-docking strain](post_docking_strain.csv) · [Raw contacts](atom_contacts.csv) · [Polar-H geometry](hydrogen_bond_candidates.csv) · [Preparation/input provenance](experiment.json) · [Pose figures](packing_recovery.pdf)

**Next step: review the 53 stereo 01 post-docking recovery, strain and contact results alongside the completed 6/39 paired redocking results, then decide whether to write an updated shortlist-review snapshot.**
