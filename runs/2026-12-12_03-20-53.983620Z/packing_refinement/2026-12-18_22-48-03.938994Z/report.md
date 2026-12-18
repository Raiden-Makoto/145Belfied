# Bounded refinement of 53 stereo 01 core 01

**Primary feasibility passed.** Without any hydrogen-bond force, the primary 0.5 Å pocket-aware arm changes the median sampled-reference MMFF penalty from **25.39 to 16.71 kcal/mol**, with median paired decrease **8.67 kcal/mol**. This tests nearby compatible geometries, not independent docking recovery or affinity.

| Receptor | Primary joint feasible | Native pocket controls | Median penalty after, kcal/mol | Posthoc observed-position H-bond endpoints |
|---|---:|---:|---:|---:|
| baseline | 5/5 | 5/5 | 16.22 | 4/5 |
| mm_30 | 5/5 | 5/5 | 19.06 | 2/5 |
| mp0 | 5/5 | 5/5 | 16.96 | 3/5 |

Primary endpoint penalties span 16.07–22.25 kcal/mol; paired decreases span 3.27–9.34. Maximum individual movement is 0.532 Å under the predeclared 0.55 Å evaluation allowance. The 0.5 Å window is soft. Pose RMSD to each original spans 0.036–0.392 Å without fitting.

All primary endpoints retain both predeclared modeled references below 2 Å: core-01 baseline-leader RMSD spans 0.041–0.390 Å, and the shared pooled baseline leader spans 1.475–1.559 Å. The references are frozen source poses, not experimental ligand truth.

Maximum primary pocket overlap is 0.516 Å (0.5 Å bumper target; >1 Å is severe). Primary endpoints have no repaired or repositioned-observed atom contacts. Cys CA/CB/SG and ligand beta are fixed; all amide states, true 3D stereochemistry, original-grid containment, intra-adduct/pocket overlap and the adjacent covalent angle are checked independently. Maximum covalent-angle change is 3.001° under the unchanged 3° + 0.1° evaluation allowance.

## Controls and sensitivity

| Window (Å) | Arm | Converged | Geometry passed | Both families retained | Joint feasible | Median intrinsic decrease, kcal/mol |
|---:|---|---:|---:|---:|---:|---:|
| 0.25 | position_only | 15/15 | 12/15 | 15/15 | 12/15 | 8.09 |
| 0.25 | pocket_no_contact | 15/15 | 15/15 | 15/15 | 15/15 | 7.40 |
| 0.5 | position_only | 15/15 | 15/15 | 15/15 | 15/15 | 7.29 |
| 0.5 | pocket_no_contact | 15/15 | 15/15 | 15/15 | 15/15 | 8.67 |
| 1.0 | position_only | 15/15 | 6/15 | 15/15 | 6/15 | 12.81 |
| 1.0 | pocket_no_contact | 15/15 | 15/15 | 15/15 | 15/15 | 10.23 |

All 120 attempts converged: 15 existing candidate winners ×3 windows ×2 arms =90, plus 15 already-recovered native poses ×2 arms at the primary window =30. At least 4/5 joint-feasible candidate endpoints and native pocket controls are required under each receptor. Joint feasibility requires geometry, both family references <2 Å and >0.05 kcal/mol intrinsic decrease; it never requires a hydrogen bond. The 0.25 and 1.0 Å arms are sensitivity checks. No tolerance was changed after execution.

Three position-only 0.25 Å endpoints exceed the movement allowance and remain failures. Nine position-only 1.0 Å endpoints have severe pocket overlaps and remain failures. Lower intrinsic energy without pocket compatibility is not a successful refinement. Every window starts from the original pose, preventing cumulative drift.

## Hydrogen bonds are observations, not forces

- Signature [5, 'receptor_donor', 'A333', 'ND2', 'observed_position']: support {'baseline': 4, 'mm_30': 2, 'mp0': 3}; persistent in ≥4/5 seeds under every receptor: False.

These contacts are posthoc geometric candidates using optimized explicit ligand hydrogens and the unchanged prepared receptor donors/acceptors (D–A ≤3.5 Å, H–A ≤2.6 Å, D–H–A ≥120°). Original docked winners had no detected N/O hydrogen bond. A contact that appears after local optimization is not independent confirmation or a demonstrated binding mechanism. It was neither targeted nor part of pass/fail or representative selection.

## Protocol and limits

The unchanged 6/39 position, steric, amide, covalent-angle, convergence and fixed-cap protocol is reused through the frozen helper. Only the position-only and pocket/no-contact arms are allowed; contact-force settings are absent. Pocket virtual points supply repulsive distance bumpers and no attractive interaction, solvent or entropy term. Fresh constraint-free MMFF94 evaluations report intrinsic energy against the unchanged product-specific finite sampled reference. Objective-minus-fresh-MMFF residuals are diagnostic and include sub-0.001 kcal/mol negative numerical differences; they are not isolated physical interaction energies.

Native controls begin near the observed ligand and are position-bounded; they check local geometric behavior, not new docking validation. The 53 result still needs preparation and refined/control redocking at the same search budget as 6/39. Its approximately 16.7 kcal/mol locally refined median must not be directly compared as affinity with the 15.4–15.5 kcal/mol post-docking 6/39 result: these are different stages and product-specific references. The shortlist remains a pose-validation priority list.

Selected **candidate_053_site_01_stereo_01__core_01__baseline__seed_1511__window_0.5__pocket_no_contact** by median intrinsic energy among eligible baseline primary endpoints, not lowest energy. The paired SDFs preserve candidate-53 provenance and the common covalent frame; no new docking score is assigned.

[Refined representative](refined_representative.sdf) · [Matched unrefined control](unrefined_matched_control.sdf)

[All attempts](refinement_metrics.csv) · [Window/arm summary](window_arm_summary.csv) · [Per-receptor results](receptor_summary.csv) · [Posthoc H-bond geometry](hydrogen_bond_observations.csv) · [Figures](packing_refinement.pdf) · [Geometries](refined_geometries.sdf) · [Provenance](refinement.json)

**Next step: re-prepare and redock the 53 refined/control pair with native controls, matching the 6/39 fresh-seed search budget, to test recovery after refinement.**
