# Shortlist follow-up: paired preparation and sampling test

**6 unique adducts, two starting preparations, five fresh seeds per preparation, 50 searches per seed: 3000 searches.** Original and independently embedded inputs retain the same product graph, stereochemistry, receptor, scoring function and search limits. Seeds are paired between preparations and do not repeat the exploratory seeds.

**Outcome:** 0 products reproduce the pilot under both preparations; 1 show cross-preparation agreement with unresolved pilot assignment; 3 are preparation-sensitive, 1 ranking-sensitive, and 1 sampling-inconsistent. Technical pose validity alone therefore does not support score-based prioritization of the shortlist.

A pose family is called reproducible here when the lowest-score pooled family is first-ranked in at least four seeds under each preparation. This is a fixed consistency description, not a candidate-native RMSD accuracy test or a statistical probability. Contact screening retains the same conservative geometry and atom-origin definitions as the inspection.

| Product | Assessment | Leading-pose RMSD A–B | Pooled family top 1 seeds A / B | Pilot family top 1 seeds A / B | Best scores A / B |
| --- | --- | ---: | --- | --- | --- |
| candidate_006_site_01_stereo_01 | preparation_sensitive | 9.35 Å | 0/5 / 5/5 | 5/5 / 0/5 | -11.53 / -11.81 |
| candidate_006_site_01_stereo_02 | preparation_sensitive | 7.54 Å | 0/5 / 5/5 | 5/5 / 0/5 | -10.86 / -11.36 |
| candidate_012_site_01_stereo_01 | cross_preparation_agreement | 1.86 Å | 5/5 / 5/5 | 5/5 / 0/5 | -11.48 / -12.32 |
| candidate_012_site_01_stereo_02 | sampling_inconsistent | 1.97 Å | 2/5 / 5/5 | 2/5 / 0/5 | -10.95 / -11.99 |
| candidate_053_site_01_stereo_01 | ranking_sensitive | 3.11 Å | 5/5 / 0/5 | 5/5 / 0/5 | -13.89 / -13.55 |
| candidate_053_site_01_stereo_02 | preparation_sensitive | 4.33 Å | 0/5 / 5/5 | 5/5 / 0/5 | -13.66 / -13.72 |

A = reviewed original preparation; B = independent ETKDG/MMFF preparation. RMSDs are symmetry-corrected parent-heavy-atom distances in the fixed receptor frame, without superposition. The full preparation audit records seeds, convergence, trans-secondary-amide checks and initial separation.

Distance-cutoff grouping is not transitive: a pose can lie within 2 Å of another preparation and still lie outside 2 Å of the pilot. `cross_preparation_agreement` describes the tested preparations only; it does not establish a distinct new binding mode or unqualified pilot replication.

| Product | Winning-pose RMSD range to pilot: A | Winning-pose RMSD range to pilot: B |
| --- | ---: | ---: |
| candidate_006_site_01_stereo_01 | 0.017–0.032 Å | 9.347–9.365 Å |
| candidate_006_site_01_stereo_02 | 0.005–0.024 Å | 7.523–7.548 Å |
| candidate_012_site_01_stereo_01 | 0.533–0.573 Å | 2.065–2.071 Å |
| candidate_012_site_01_stereo_02 | 0.028–9.371 Å | 9.175–9.191 Å |
| candidate_053_site_01_stereo_01 | 0.285–1.147 Å | 3.013–3.073 Å |
| candidate_053_site_01_stereo_02 | 0.010–0.054 Å | 4.319–4.344 Å |

The cross-preparation comparison removes representation-only tetrahedral tags at symmetric cage atoms while preserving actual stereocenters. Top-five representatives are recomputed from every QC-valid raw pose with the same 2 Å cutoff. Original engine outputs and per-condition analysis files remain unchanged. This avoids counting equivalent atom labelings as different pose families.

## Contact persistence and model exposure

| Product | Pilot directional contacts retained under both preparations | Top-one seeds near rebuilt atoms A / B | Pose QC valid / total |
| --- | --- | --- | ---: |
| candidate_006_site_01_stereo_01 | 0/2 | 0/5 / 0/5 | 500/500 |
| candidate_006_site_01_stereo_02 | 0/2 | 0/5 / 0/5 | 500/500 |
| candidate_012_site_01_stereo_01 | 1/1 | 0/5 / 0/5 | 500/500 |
| candidate_012_site_01_stereo_02 | 0/1 | 0/5 / 0/5 | 500/500 |
| candidate_053_site_01_stereo_01 | No pilot contacts to test | 0/5 / 0/5 | 500/500 |
| candidate_053_site_01_stereo_02 | 0/1 | 0/5 / 0/5 | 500/500 |

Hydrogen-bond candidates are geometric observations using the actual modeled polar hydrogens, not measured interaction energies. Lack of a detected protein contact does not establish inactivity. Rebuilt-atom proximity does not establish that a repair caused a pose.

## Frozen preparation differences

Both inputs have checked trans-like secondary amides. Tertiary amide orientations and rigid-ring conformations can still differ between independently minimized preparations. Index-based amide flips are recorded separately when an exact molecular symmetry can exchange the nitrogen substituents, to avoid calling equivalent branch labels different chemical rotamers.

| Product | Amide index flips >90° | Nonequivalent N-branch orientation changes |
| --- | ---: | ---: |
| candidate_006_site_01_stereo_01 | 2 | 1 |
| candidate_006_site_01_stereo_02 | 1 | 1 |
| candidate_012_site_01_stereo_01 | 1 | 0 |
| candidate_012_site_01_stereo_02 | 2 | 1 |
| candidate_053_site_01_stereo_01 | 2 | 1 |
| candidate_053_site_01_stereo_02 | 2 | 0 |

These changes are associated preparation differences, not controlled proof of the cause of a pose change. Meeko retains rigidified amides during docking; more random searches cannot enumerate a frozen bond orientation. [Meeko preparation options](https://meeko.readthedocs.io/en/develop/lig_cli_options.html), [advanced rigidification](https://apidocmeeko.readthedocs.io/en/latest/lig_prep_advanced.html). Further diagnosis should compare supported rotamers/ring conformers explicitly while retaining the same scoring protocol.

[Overlay of pilot and both new leading poses, one page per product](leading_pose_comparison.pdf). Individual PNGs are under `comparison_views/`. Seed-winning contact profiles and score distributions are saved as CSVs.

## How to use the outcome

- `reproduced_pilot_family`: the same family remains supported under deeper sampling and both starting preparations. This supports retaining the pose hypothesis for orthogonal evaluation, without establishing affinity or reaction kinetics.
- `cross_preparation_agreement`: both tested preparations support a shared cluster, but comparison to the pilot is not reproduced under both. Inspect distances and contacts before assigning a binding mode; cutoff membership alone does not prove a new family.
- `ranking_sensitive`: a common family is sampled across preparations but its score rank is not stable.
- `preparation_sensitive` or `sampling_inconsistent`: the current inputs/search do not justify narrowing the shortlist using a single best pose or score.

The next corrective step is an explicit ensemble of supported amide rotamers and rigid-ring conformers, with the same chemistry, receptor, seeds and scoring protocol. This should separate geometry choices from search depth; another identical-input rerun cannot explore a bond that preparation kept rigid. This report launches no additional searches.

No stereoisomer is silently dropped; candidates 6/39 remain shared-product provenance aliases. Candidate 53 remains a bulkier comparison. The lowest-scored pooled family is a descriptive reference, not a calibrated affinity choice. Scores can shift with frozen internal geometry even within the same product, and are uncalibrated across molecules. This test changes ligand preparation and sampling only: it does not test receptor protonation, repaired-sidechain alternatives, water, solvent free energy, or experimental inhibition. Any changed receptor model needs its native control assessed before score comparison.
