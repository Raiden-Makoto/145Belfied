# Balanced ligand-ensemble docking

Completed **3,000 candidate searches plus 250 native-control searches**, using the Apple M3 Pro GPU and unchanged 9BC2 receptor/maps, score and search limits. The fresh native control passes **5/5** seeds under the original top-five, 2 Å criterion (minimum 4/5); first-ranked recovery is 5/5.

Candidate chemistry/geometry QC: **3000/3000 valid**, **3000/3000 valid with no severe overlap** under the existing screen. All native poses also pass the original covalent geometry and stereochemistry checks.

Pooled leading-family support reaches at least 4/5 seeds in **5/6 products**, while **1/6** meet the diagnostic shared-leader criterion across both new geometry panels. Pooled convergence alone does not resolve starting-geometry dependence.

| Product | Combined leader top1 / top5 seeds | Shared new leader top1, core panels 1 / 2 | Panel-leader RMSD (Å) | Assessment |
|---|---|---|---:|---|
| candidate_006_site_01_stereo_01 | 5/5 / 5/5 | 5/5 / 0/5 | 14.12 | geometry_or_sampling_sensitive |
| candidate_006_site_01_stereo_02 | 3/5 / 5/5 | 0/5 / 5/5 | 3.72 | geometry_or_sampling_sensitive |
| candidate_012_site_01_stereo_01 | 5/5 / 5/5 | 5/5 / 0/5 | 7.41 | geometry_or_sampling_sensitive |
| candidate_012_site_01_stereo_02 | 5/5 / 5/5 | 5/5 / 0/5 | 10.51 | geometry_or_sampling_sensitive |
| candidate_053_site_01_stereo_01 | 5/5 / 5/5 | 5/5 / 5/5 | 1.51 | finite_panel_agreement |
| candidate_053_site_01_stereo_02 | 5/5 / 5/5 | 0/5 / 5/5 | 11.11 | geometry_or_sampling_sensitive |

Each product receives 100 searches per seed for five fresh seeds. Search counts are stratified equally by symmetry-distinct amide assignment, then by input member, retaining both historical preparations. The original and independent historical inputs remain provenance controls; candidate 6/39 aliases are not independent hits. Five distinct views pool all valid raw poses before score ranking and 2 Å symmetry-aware clustering: combined, new only, historical only, and separate core-01/core-02 panels. Per-assignment results and matched core-01/core-02 comparisons within each assignment are reported separately. The latter compare local starting-core RMSD, docked leading-pose RMSD, direct cross-panel support, docking scores and input MMFF energies; these energies remain separate quantities.

The two new panels each contain one geometry from every supported amide assignment. Their shared reference is the lowest-scoring new-input pose. `finite_panel_agreement` requires that reference family to be first-ranked in at least 4/5 seeds in both panels, plus clean inspected winners; `ranking_sensitive` requires top-five support in both. Otherwise the result remains geometry/sampling sensitive. This is a diagnostic consistency rule, not an experimental binding-validation gate. Core 01 is the lowest-MMFF geometry within the assignment; core 02 is the most geometrically separated retained geometry inside the energy window. The panels are deliberate contrasting samples, not random samples of equilibrium populations. This tests a finite panel, not all possible ring conformers or thermodynamic states. It does not require chemically different amide assignments to give identical poses.

All pose comparisons use ligand-heavy-atom RMSD in the fixed receptor frame with symmetry correction and no ligand fitting. Local preparation-core RMSD is a different metric. The 2 Å grouping is a consistency heuristic, not candidate pose accuracy; greedy clusters are not transitive. Direct distances to both the combined and new-input reference, and to the earlier pilot, appear in `winning_poses.csv`.

## Contacts and limitations

| Product | Amide assignments with shared top1 family across cores | Combined top1 seeds contacting rebuilt atoms | Persistent combined top1 geometric H-bond candidates |
|---|---|---:|---|
| candidate_006_site_01_stereo_01 | assignment_01 | 5/5 | atom 4 A277:N (5/5; observed_position) |
| candidate_006_site_01_stereo_02 | None | 0/5 | atom 5 A276:OE1 (5/5; observed_position) |
| candidate_012_site_01_stereo_01 | None | 0/5 | atom 8 A276:OE1 (5/5; observed_position) |
| candidate_012_site_01_stereo_02 | None | 0/5 | atom 0 A241:NE1 (5/5; observed_position); atom 0 A277:N (5/5; observed_position) |
| candidate_053_site_01_stereo_01 | assignment_01, assignment_03 | 0/5 | None at ≥4/5 |
| candidate_053_site_01_stereo_02 | None | 5/5 | atom 25 A241:NE1 (5/5; observed_position); atom 25 A277:N (5/5; observed_position) |

Contacts use the existing atom-origin audit and actual docked polar hydrogens, including Cys277 backbone contacts and severe-overlap review. The covalent cap is excluded from noncovalent contact statistics. Combined, both new-panel and each amide-assignment pooled winner are inspected; the assignment summary includes persistent contacts and clash flags. H-bond candidates require the established distance/angle geometry; they do not measure interaction energy.

Increasing geometry coverage can expose alternative low-scoring states. Score comparisons across conformations remain heuristic; gas-phase MMFF preparation energies are not added to docking scores or treated as state probabilities. No scores establish candidate affinity, kinetics, selectivity or efficacy. Per-input budgets are smaller than the prior paired study, so changes in consistency do not isolate a geometry effect. Shared seeds are replication blocks, not independent estimates of conformer populations.

[View summary](view_summary.csv) · [Assignment summary](assignment_summary.csv) · [Matched core pairs](core_pair_summary.csv) · [All pose QC](pose_metrics.csv) · [Winning poses and distances](winning_poses.csv) · [Contact audit](winning_pose_profiles.csv) · [Pose figures](leading_ensemble_poses.pdf) · [Provenance and results](analysis.json)

**Next step: Test Glu329 side-chain sensitivity for the recurring families that contact its rebuilt atoms, retaining state-specific families without those contacts as comparisons and rechecking native recovery for each receptor variant.**
