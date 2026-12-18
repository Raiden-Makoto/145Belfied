# Fresh-seed redocking of the refined/control pair

Executed **2250 searches** from a predeclared maximum of 2,250: 750 native-control searches and up to 1,500 paired candidate searches. The two chemically identical inputs differ in their fixed geometry, and share candidate-6/39 provenance. Receptor grids, protonation, score and search limits remain unchanged.

| Receptor | Native top-five / first-ranked recovery | Gate |
|---|---|---|
| baseline | 5/5 / 5/5 | passed |
| mm_30 | 5/5 / 5/5 | passed |
| mp0 | 5/5 / 5/5 | passed |

Candidate QC: 1500/1500 chemistry/geometry valid; 1500/1500 also pass the existing severe-overlap screen.

| Receptor | Input | Target-family top1 / top5 seeds | Any clean raw target seeds | Gln276 top1 / clean joint seeds | Winner MMFF penalty median [range], kcal/mol |
|---|---|---|---:|---:|---|
| baseline | refined | 5/5 / 5/5 | 5/5 | 5/5 / 5/5 | 15.5 [15.4–15.6] |
| baseline | unrefined | 5/5 / 5/5 | 5/5 | 5/5 / 5/5 | 18.0 [17.8–18.6] |
| mm_30 | refined | 5/5 / 5/5 | 5/5 | 5/5 / 5/5 | 15.4 [15.2–15.8] |
| mm_30 | unrefined | 5/5 / 5/5 | 5/5 | 5/5 / 5/5 | 18.0 [17.8–18.3] |
| mp0 | refined | 4/5 / 5/5 | 5/5 | 4/5 / 4/5 | 15.4 [15.4–32.5] |
| mp0 | unrefined | 5/5 / 5/5 | 5/5 | 5/5 / 5/5 | 18.0 [17.9–18.5] |

## Interpretation

Both prepared geometries recover the modeled family and its observed-atom Gln276 contact in at least 4/5 clean first-ranked poses under every qualified receptor. Re-preparation and fresh stochastic search therefore retain this family within the tested frozen geometries. This does not establish a candidate experimental pose or binding affinity.

Across the 15 matched seed/receptor winner pairs, the refined-minus-control MMFF penalty difference has median **-2.63 kcal/mol** (range -3.11 to 14.45); negative values favor lower intrinsic deformation for the refined input. This describes the finite matched comparison, without treating receptor variants as independent biological replicates.

**Ranking exception — mp0 / refined, seed 5101:** the first-ranked competing pose lies 15.37 Å from the target, loses the Gln276 contact, and has a 32.46 kcal/mol intrinsic penalty. Its repaired-atom contacts are A329:CD, A329:OE2. The target family remains at distinct rank [2], only 0.06 kcal/mol behind in docking score, with its contact retained and penalty 15.43 kcal/mol. This is a ranking failure rather than failure to sample the family. No threshold or score was changed to remove it.

The prepared refined penalty was about 9.9 kcal/mol. Post-docking penalties must be compared with that starting value as well as the unrefined control: preservation of the family/contact alone does not mean that the full local-refinement strain reduction survived.

## Preparation and recovery definition

- **refined**: maximum receptor-frame preparation error 0.0013 Å; prepared H-optimized MMFF reference penalty 9.88 kcal/mol; Gln276 geometric contact retained.
- **unrefined**: maximum receptor-frame preparation error 0.0010 Å; prepared H-optimized MMFF reference penalty 18.56 kcal/mol; Gln276 geometric contact retained.

Meeko tether alignment applied a global rotation to both inputs. A proper rigid-body transform restored the original receptor frame after an internal all-heavy-atom fit below 0.001 Å. No internal deformation was repaired or hidden. Unique tether identity, true graph/stereochemistry, rigid amides, full coordinate-frame preservation and actual prepared polar-H contact geometry were checked. The preparation-only contact helper score slot is discarded and is not a docking score.

Each input receives 50 searches per seed for five fresh paired seeds under every native-qualified receptor. This is ordinary stochastic torsion search, without loading a prior population or adding contact/position restraints. The frozen rings, bond geometry and amide states are pose-derived: this tests recovery conditional on those geometries, not independent molecular-geometry generation. [AutoDock-GPU options](https://github.com/ccsb-scripps/AutoDock-GPU/blob/develop/README.md).

The common modeled-family reference is the checked refined SDF. All comparisons use symmetry-aware ligand-heavy-atom RMSD below 2 Å in the fixed receptor frame without fitting. Original-control-reference recovery is also tabulated to reveal cutoff sensitivity. At least 4/5 top-five seeds is the candidate family-recovery criterion; first-ranked support, observed Gln276 contacts and intrinsic energy are reported separately. Native controls retain the original ≥4/5 top-five, ≤2 Å gate, and failed receptors are excluded without replacement. This is a modeled-family consistency test rather than candidate pose-accuracy validation.

All valid raw poses are considered before distinct-pose ranking. A source-family-like clean raw pose can be present below rank five; raw recovery and score gaps are retained instead of inferring sampling failure from ranking alone. Chemistry, true 3D stereo, anchors, covalent distance, amide rigidity and original-grid bounds are checked. Selected winners and top-five/family witnesses receive full Cys277-backbone contact review using actual docked polar H atoms.

## Intrinsic-energy follow-up

Post-docking strain is measured by regenerating/optimizing hydrogens while fixing every docked heavy atom, with the same MMFF94 constant-dielectric capped-adduct model and fixed sampled reference used before refinement. No post-docking heavy-atom relaxation improves these diagnostic energies. Top-five representatives and raw target-family witnesses are included. Winner penalties and recovered-family penalties are kept separate when a competing family wins. Paired-seed deltas can compare different optimized poses and are not binding-free-energy differences. MMFF energies are never added to docking scores.

[Case recovery](case_summary.csv) · [Paired seeds](paired_seed_comparison.csv) · [All pose QC](pose_metrics.csv) · [Post-docking strain](post_docking_strain.csv) · [Raw contacts](atom_contacts.csv) · [Polar-H geometry](hydrogen_bond_candidates.csv) · [Preparation/input provenance](experiment.json) · [Pose figures](paired_recovery.pdf)

**Next step: compare the recovered 6/39 family with candidate 53 stereo 01 using the completed recovery, observed-contact and strain evidence, then update the shortlist with an explicit priority and remaining limitations.**
