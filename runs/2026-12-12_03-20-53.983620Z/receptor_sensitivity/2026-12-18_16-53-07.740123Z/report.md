# Glu329 distal-tip sensitivity

Both flagged original families were recovered under the baseline receptor but were absent from all clean raw search outputs under both alternate tips (0/5 seeds each). The 53 stereo 01 comparison retained its leading family in at least 4/5 first-ranked seeds under every qualified receptor. These results flag receptor-dependent pose hypotheses within the tested tip panel and finite search budget.

Executed **2550 searches** from a predeclared maximum of 2,550. The receptor panel contains the original preparation plus CCTBX library `mm-30` and `mp0` distal-tip alternatives. Only Glu329 CD/OE1/OE2 coordinates change in each PDBQT; charges, types and all observed protein coordinates are fixed. Protein-H HG2/HG3 rotate with the missing tip to preserve local geometry. No new protonation assignment or receptor-wide preparation is performed.

Library chi1 is used to choose the family nearest the observed N–CA–CB–CG torsion. The observed CG remains fixed; only library chi2/chi3 targets are applied. The two alternatives were chosen using protein-only clash checks, without native or candidate coordinates or scores. These are constrained-tip hypotheses, not full experimentally observed rotamers or an exhaustive receptor ensemble. [CCTBX side-chain angle library](https://cctbx.github.io/mmtbx/mmtbx.rotamer.html).

| Receptor | Native top-five recovery | First-ranked recovery | Native gate |
|---|---:|---:|---|
| baseline | 5/5 | 5/5 | passed |
| mm_30 | 5/5 | 5/5 | passed |
| mp0 | 5/5 | 5/5 | passed |

Each native gate retains the original five-seed, 50-search-per-seed protocol, 2 Å top-five criterion and 4/5 minimum. Candidates run only for native-qualified receptors; failed receptors are reported and excluded without replacement.

Candidate QC: **1800/1800** poses pass chemistry/geometry checks; **1800/1800** also pass the severe-overlap screen.

| Product | Receptor | Baseline-family top1 / top5 seeds | Baseline-family any clean pose seeds | Source-family top1 seeds | Rebuilt-tip contact seeds |
|---|---|---|---:|---:|---:|
| candidate_006_site_01_stereo_01 | baseline | 5/5 / 5/5 | 5/5 | 5/5 | 5/5 |
| candidate_006_site_01_stereo_01 | mm_30 | 0/5 / 0/5 | 0/5 | 0/5 | 0/5 |
| candidate_006_site_01_stereo_01 | mp0 | 0/5 / 0/5 | 0/5 | 0/5 | 0/5 |
| candidate_053_site_01_stereo_02 | baseline | 4/5 / 4/5 | 4/5 | 4/5 | 4/5 |
| candidate_053_site_01_stereo_02 | mm_30 | 0/5 / 0/5 | 0/5 | 0/5 | 0/5 |
| candidate_053_site_01_stereo_02 | mp0 | 0/5 / 0/5 | 0/5 | 0/5 | 0/5 |
| candidate_053_site_01_stereo_01 | baseline | 5/5 / 5/5 | 5/5 | 5/5 | 0/5 |
| candidate_053_site_01_stereo_01 | mm_30 | 5/5 / 5/5 | 5/5 | 5/5 | 0/5 |
| candidate_053_site_01_stereo_01 | mp0 | 5/5 / 5/5 | 5/5 | 5/5 | 0/5 |

## Interpretation

- **candidate_006_site_01_stereo_01: tip_dependent_family_or_sampling** (Glu329_contact_target).
- **candidate_053_site_01_stereo_02: tip_dependent_family_or_sampling** (Glu329_contact_target).
- **candidate_053_site_01_stereo_01: family_retained_across_tested_tips** (pose_consistent_comparison).

| Product | Input panels retaining their own baseline family across receptors (≥4/5 top1 each) |
|---|---|
| candidate_006_site_01_stereo_01 | core_02 |
| candidate_053_site_01_stereo_02 | core_01 |
| candidate_053_site_01_stereo_01 | core_01, core_02 |

Each input panel uses its own baseline reference; separate panel entries need not represent the same pose family. Stable alternative-input families remain hypotheses for strain/contact review even when the originally pooled winning family is tip-sensitive. This experiment flags particular pose families rather than excluding their parent compounds.

For each product, two unchanged geometries from its previously winning amide assignment receive 20 searches each per seed. The same five fresh seeds, six ligand inputs, grid dimensions, docking score and other search limits are used across receptor variants. The stable 53 stereo 01 family is a comparison, not an affinity standard. This is a focused same-assignment experiment; it does not rerun the full amide ensemble or resolve its other geometry sensitivities. Five seeds at 20 runs per input provide a sensitivity screen; a 4-versus-3 split can reflect sampling variation. Retention/loss labels do not estimate statistical significance or equilibrium populations.

Every family comparison uses direct symmetry-aware ligand-heavy-atom RMSD below 2 Å in the fixed receptor frame without ligand fitting. Baseline-family support uses the fresh baseline leading pose; source-family support uses the prior ensemble leading pose. If the baseline does not reproduce the source family in at least 4/5 first-ranked seeds, or its own leading family lacks 4/5 first-ranked support, changes are not classified as a clean Glu329-specific effect. With source reproduction and clean winners, retained family means baseline-family first-ranked support in at least 4/5 seeds for all qualified tips; retained top-five support with changed ranking is reported separately.

Per-core tables and paired-seed winner distances show changes for identical ligand preparations. Paired score differences compare separately optimized poses, not fixed-pose interaction energies or affinity changes. Raw family recovery examines every valid search output, separately counting the subset without severe overlap. A family found in clean raw poses in at least 4/5 seeds under every receptor but absent from the top-five criterion is flagged as ranking beyond top five; its absence from selected poses alone is not evidence that it was never sampled. Geometric contacts use actual docked polar hydrogens and the original atom-origin audit; proximity to a modeled atom does not itself prove a favorable interaction.

[View and core summaries](view_summary.csv) · [Raw family recovery and score gaps](raw_family_recovery.csv) · [Paired winner distances](winning_poses.csv) · [All-pose QC](pose_metrics.csv) · [Contact audit](winning_pose_profiles.csv) · [Pose figures](sensitivity_poses.pdf) · [Provenance/results](analysis.json)

**Next step: assess ligand strain and persistent observed-atom contacts for the receptor-stable input families listed above before selecting a small confirmation shortlist.**
