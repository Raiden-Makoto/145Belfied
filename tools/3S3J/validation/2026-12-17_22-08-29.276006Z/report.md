# External pose-ranking validation: 3S3J

The receptor-map-only score was tested on a different covalent inhibitor without changing score weights, seeds, search budget, RMSD threshold, or clustering. 3S3J was selected for its DON-derived thioether chemistry before examining docking outcomes.

**Primary requirement:** at least 4/5 seeds recover the native pose within 2 Å among the five highest-ranked distinct poses. Top-one recovery is an additional outcome.

| Method | Top-one recovery | Top-five recovery | Primary result |
| --- | ---: | ---: | --- |
| Original total score | 0/5 | 1/5 | Fail |
| Receptor maps only | 1/5 | 1/5 | Fail |

| Seed | Original best top-five RMSD (Å) | Map-only best top-five RMSD (Å) | Map-only result |
| --- | ---: | ---: | --- |
| 11 | 2.94023 | 2.96937 | Fail |
| 23 | 2.18094 | 2.18094 | Fail |
| 37 | 2.95399 | 2.95399 | Fail |
| 53 | 2.97361 | 2.97361 | Fail |
| 71 | 1.04516 | 1.04516 | Pass |

## Input and execution checks

All 250 searches completed. Native RMSD uses all 42 observed inhibitor heavy atoms in the fixed receptor frame with chemical-graph symmetry correction and no superposition. The starting conformer was independently embedded, approximately 11.97 Å from native. Output chemistry, stereochemistry, anchors, covalent bond length, and fixed amide geometry were checked for every pose.

The assembled product omits precursor leaving atoms (PHQ chloride, DON diazo nitrogens, and internal peptide OXT groups); the terminal leucine carboxylate is modeled at net −1 charge. All peptide/carbamate C–N bonds are rigidified. Atom identities and product chemistry are recorded in the manifest and mapping table.

The receptor needed 120 missing sidechain atoms across 29 residues. They were transferred from 2Q3Z using retained N/CA/CB attachment frames, then sampled in three-state rotamers against protein atoms only. No holdout ligand coordinates were used to select repair rotamers. All observed backbone coordinates were preserved; unresolved whole residues were not built.

This is an external-ligand test with a template-repaired receptor, not fully independent receptor validation. The missing Arg317 sidechain is near the pocket, and its modeled rotamer is a material uncertainty. Waters/sulfates remain omitted and His335 remains HIP. It is one additional complex and does not establish general affinity ranking.

## Sampling check

| Seed | Best sampled RMSD (Å) | Sampled poses within 2 Å |
| --- | ---: | ---: |
| 11 | 2.78350 | 0 |
| 23 | 2.18094 | 0 |
| 37 | 2.78996 | 0 |
| 53 | 2.66182 | 0 |
| 71 | 1.04516 | 1 |

## Decision

Receptor-map-only reranking fails the predeclared external criterion and is not adopted for screening. The apparent gain on the development complex does not establish transferable pose recovery. The full sampling table distinguishes missed sampling from missed ranking; receptor-repair and fixed-geometry uncertainties remain explicit.

Both successful and unsuccessful preparation attempts remain recorded. No docking-score weights or acceptance thresholds were tuned to this result. No generated candidate was docked.

A supplementary check also treats terminal carboxylate oxygens as resonance-equivalent in RMSD and clustering. Both methods still pass only 1/5 seeds; the failed-validation conclusion is unchanged.
