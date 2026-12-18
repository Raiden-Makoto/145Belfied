# Exploratory docking against 9BC2

**16 reviewed candidates, 21 variant records, 19 unique adduct products.** Completed 95 seed jobs / 950 searches with 10 searches per seed and five fixed seeds.

Backend: AutoDock-GPU v1.6, OpenCL device **Apple M3 Pro**.

Chemistry/geometry-valid poses: **950/950**. Poses without severe overlaps under the defined cutoff: **950/950**. Overlap counts are review flags, not unreported deletions. Both all-valid and no-severe-overlap scores are retained.

The lowest-score cluster appears among first-ranked poses in at least four seeds for **16/19 products**; among top-five distinct poses for **16/19 products**. These are exploratory consistency measures, not native RMSD accuracy tests.

Candidates 6 and 39 lead to the same two saturated adducts after their alkene geometry is removed. Each shared product was docked once; both candidate/variant provenance links remain in `variant_summary.csv` and pose SDF properties. Those aliases are not independent hits.

The best-scored pose lies within 4 Å of a receptor residue with repaired sidechain atoms for **13/19 products**. The affected residue IDs are recorded in `product_summary.csv`. This is residue-level proximity, not proof that the contact is specifically to a rebuilt atom; it identifies receptor-model sensitivity to inspect.

## Product results

Rows are ordered by the best reported AutoDock-GPU score for inspection. Different molecules and sizes are not calibrated into affinities by this ordering. Stereo numbers identify separate prepared configurations, not confidence rankings.

| Candidate(s) / stereo | Best score | Median seed-best | Lowest-score cluster: top 1 / top 5 seeds | No severe overlap poses |
| --- | ---: | ---: | --- | ---: |
| 53 / 01 | -13.88 | -13.88 | 5/5 / 5/5 | 50/50 |
| 29 / 01 | -13.74 | -13.74 | 5/5 / 5/5 | 50/50 |
| 53 / 02 | -13.66 | -13.66 | 5/5 / 5/5 | 50/50 |
| 42 / 01 | -13.65 | -13.64 | 5/5 / 5/5 | 50/50 |
| 21 / 01 | -13.29 | -13.26 | 4/5 / 4/5 | 50/50 |
| 15 / 01 | -12.95 | -12.93 | 5/5 / 5/5 | 50/50 |
| 55 / 01 | -12.93 | -12.06 | 3/5 / 3/5 | 50/50 |
| 48 / 01 | -12.89 | -11.85 | 1/5 / 2/5 | 50/50 |
| 30 / 01 | -12.85 | -12.54 | 1/5 / 1/5 | 50/50 |
| 52 / 01 | -12.74 | -12.74 | 5/5 / 5/5 | 50/50 |
| 52 / 02 | -12.60 | -12.59 | 5/5 / 5/5 | 50/50 |
| 41 / 01 | -12.55 | -12.54 | 5/5 / 5/5 | 50/50 |
| 32 / 01 | -12.14 | -12.14 | 5/5 / 5/5 | 50/50 |
| 28 / 01 | -12.04 | -12.04 | 5/5 / 5/5 | 50/50 |
| 6/39 / 01 | -11.53 | -11.52 | 5/5 / 5/5 | 50/50 |
| 12 / 01 | -11.48 | -11.48 | 5/5 / 5/5 | 50/50 |
| 12 / 02 | -10.92 | -10.92 | 5/5 / 5/5 | 50/50 |
| 6/39 / 02 | -10.86 | -10.86 | 5/5 / 5/5 | 50/50 |
| 44 / 01 | -10.83 | -10.82 | 5/5 / 5/5 | 50/50 |

Scores are reported in kcal/mol using the original engine scoring function. They do not estimate reaction rates or establish potency.

[Best docking score per seed: standalone figure (PDF)](seed_score_variability.pdf). Ranges describe search variability, not confidence intervals.

## Pose quality and interpretation

- Chemical graph, stereochemistry, fixed protein CA/CB anchors, covalent sulfur–beta bond, rigid-amide geometry, and map bounds are checked for every reconstructed pose. Invalid poses remain in pose metrics with reasons and are excluded from clustering/selected SDFs.
- Severe nonbonded overlaps use heavy-atom vdW overlap greater than 1 Å. Receptor counts exclude covalently linked Cys277; intraligand counts exclude atom pairs separated by three or fewer bonds. This coarse screen is not a complete energetic or chemical validation.
- Pose agreement uses symmetry-corrected inhibitor-heavy-atom RMSD within each product, in the fixed receptor frame, without superposition. The 2 Å cutoff measures clustering; no candidate has a known native pose for an accuracy test.
- Per-seed top-five distinct poses are saved under each product’s `poses/`. `pose_metrics.csv` retains every reconstructed pose, `seed_metrics.csv` records independent-seed results, and `cluster_metrics.csv` gives cross-seed agreement.
- The receptor, maps, executable, and candidate inputs are hashed and shared with the passed 9BC2 native reference. The reduced ten-search exploratory budget is recorded explicitly; candidates are not assigned the native benchmark’s 4/5 recovery pass/fail label.
- Rigid-receptor assumptions, repaired sidechains, His335 HIP, omitted waters, input protonation states, single starting amide rotamers, original-score ranking limits, and limited sampling remain. The deferred candidates were not docked.

## Next interpretation step

Inspect representative poses and their contacts in the consistent clusters, especially score outliers or products whose best-scored pose has overlaps or poor seed agreement. Any larger follow-up should preserve stereoisomer identity, consider preparation sensitivity, and avoid treating duplicate aliases or raw docking-score order as independent biological evidence.
