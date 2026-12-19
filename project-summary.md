# TG2Scout — agent handoff

Last verified: 2026-12-19, after completing Deliverable #1 (`deliverable_01`).
Repository baseline before this handoff: commit `8e4c7cc` (plus uncommitted Deliverable #1 checkpoint work).

## Start here

**Checkpoint reached: Deliverable #1 is complete and verified.** No project compute jobs are running. All upstream evidence (53 paired redocking, updated shortlist, 9BC2 His335 protonation sensitivity, and DuckDB-linked Deliverable #1 export) is complete, hash-verified, and byte-for-byte reproducible.

Key entrypoints for continuing later:

1. [Deliverable #1 report](runs/2026-12-12_03-20-53.983620Z/deliverable/2026-12-19_04-41-20.061137Z/report.md) and [active deliverable pointer](runs/active_deliverable.json).
2. [Updated post-53 shortlist review](runs/2026-12-12_03-20-53.983620Z/shortlist_review/2026-12-19_02-31-23.812150Z/report.md) and [active shortlist pointer](runs/active_shortlist.json).
3. [9BC2 His335 protonation sensitivity report](runs/2026-12-12_03-20-53.983620Z/protonation_sensitivity/2026-12-19_03-32-24.922674Z/report.md).
4. [53 paired redocking report](runs/2026-12-12_03-20-53.983620Z/packing_redocking/2026-12-19_01-59-02.049796Z/report.md) and [6/39 paired redocking report](runs/2026-12-12_03-20-53.983620Z/paired_redocking/2026-12-18_22-10-21.035466Z/report.md).

Continuation options when resuming: commit this checkpoint, investigate a held product (e.g. `candidate_053_site_01_stereo_02` or `candidate_012_*`), or expand Mol2Mol generation beyond the initial 60 attempts.

## Purpose, scope and working preferences

TG2Scout is an exploratory computational pipeline for human transglutaminase 2 (TG2), motivated by celiac disease. It links provenance-tracked ChEMBL data, R/SQL seed selection, a **pretrained** Mol2Mol generator, chemistry review, covalent-adduct preparation, validated native docking and candidate pose/strain investigations. No generator training or fine-tuning has been performed. Current results demonstrate a working computational pipeline and specific pose hypotheses, not measured affinity, selectivity, reaction kinetics, drug efficacy or treatment benefit.

- Work from the actual `TG2Scout` project root. Older session metadata may still name the former `BigMacCeliac` directory. Legacy filenames such as `BigMacCeliac.session.sql` and `celiac.duckdb` still exist; their names do not identify a different project.
- The user expects execution of authorized work, not a README-only plan. Keep expensive new phases bounded and explicit. Respect a halt immediately.
- End responses with the concrete next step.
- **Hide all user, home and temporary paths** in reports, logs and messages. Persist project-relative paths and use the redacting launchers. Python helper: `scripts/common/path_privacy.py`; R helper: `scripts/common/paths.r` / `public_path()`.
- Use Conda and the existing installed toolchain. There is no need to download/reinstall tools for the next task.
- Use R entrypoints for workflow phases; Python handles RDKit/Meeko/docking computations. Keep scripts under their task/phase directories.
- Shared TOMLs live directly in `runs/`; result snapshots live under the generation run and phase-specific UTC timestamps. Do not make a separate copy of the sampling TOML for every generation run.
- Preserve historical experiment files and the scripts/configs recorded in their input hashes. Several earlier producers are now frozen scientific inputs. Prefer new phase-specific scripts/configs over modifying them.
- Raw tool logs, XML/DLG outputs, environments and downloaded tools are ignored by Git. Keep scientific summaries, checked inputs, pose exports, manifests and meaningful tests. Do not add disposable compatibility/test logs to the repository.

## Environment and installed packages

Hardware/platform: Apple Silicon **Apple M3 Pro**, macOS/Darwin 27, `arm64`. Run commands from the project root.

### Generation environment

Conda environment **`celiac-reinvent`**, specified by [environment.yml](environment.yml).
Verified installed versions:

| Component | Version |
|---|---|
| Python | 3.11.18 |
| PyTorch | 2.13.0 |
| RDKit | 2026.9.3 |
| NumPy | 2.4.6 |
| SciPy | 1.17.1 |
| pandas / Polars | 3.1.2 / 1.44.2 |
| apted / mmpdb | 1.0.3 / 2.1 |

The environment also specifies torchvision, tensorboard, MolVS, pydantic, python-dotenv, xxhash, matplotlib, Pillow, PyYAML, psutil, requests, tqdm and pytest tooling. Conda supplies the main libraries; apted/mmpdb are pip dependencies inside Conda. Conda's PyTorch build requires `setuptools <82`, so run the pinned REINVENT source directly instead of letting pip replace the environment to satisfy upstream metadata.

REINVENT4 v4.9 source is at `tools/REINVENT4/`, pinned to commit `0f075b349ed22015e0406350c6f426701bb0815d`. Source provenance: [tools/REINVENT4.source.txt](tools/REINVENT4.source.txt). Pretrained checkpoint: `models/pubchem_ecfp4_with_count_with_rank_reinvent4_dict_voc.prior` (81,205,029 bytes); provenance: [models/mol2mol.source.txt](models/mol2mol.source.txt).

Use:

```sh
bash scripts/generation/reinvent.sh --help
```

The launcher selects the environment, runs the pinned source and redacts paths. Generation uses **PyTorch MPS**, configured in `runs/sampling.toml`; the initial batch completed successfully on MPS. Running generation against the existing configuration would overwrite its `generated.csv`.

### Docking/refinement environment

Project-local Conda prefix **`.conda/docking`**. Specification: [environment.docking.yml](environment.docking.yml); pinned installed export: [environment.docking.lock.yml](environment.docking.lock.yml).

| Component | Version / role |
|---|---|
| Python | 3.11.18 |
| RDKit | 2026.9.3; molecular graphs, stereo, MMFF diagnostics/refinement |
| NumPy / SciPy | **1.26.4** / 1.17.1 |
| Meeko | 0.8.0; tethered ligand/receptor PDBQT preparation |
| ProDy | 2.6.1; compiled natively for Apple Silicon |
| Molscrub | 0.3.2 |
| Gemmi | 0.7.5; structural data |
| CCTBX / Reduce2 | cctbx-base 2026.11; hydrogens and rotamer/geometry tools |
| matplotlib | 3.11.2 |
| AutoGrid | 4.2.9; receptor maps |
| AutoDock-GPU | v1.6 Apple Silicon OpenCL executable |

**The two environments deliberately have different NumPy versions.** Use the docking lockfile rather than upgrading its NumPy to the generation version. ProDy needs `setuptools <81`; Meeko, ProDy and Molscrub are pip packages inside the docking Conda environment.

Engine: `tools/AutoDock-GPU/bin/autodock_gpu`. Reduce2 restraint data: `tools/geostd/`. Exact release URLs, revisions and hashes: [tools/docking/toolchain_sources.json](tools/docking/toolchain_sources.json).

Always use the launcher:

```sh
bash scripts/docking/run.sh python --version
bash scripts/docking/run.sh autodock_gpu --help
bash scripts/docking/run.sh python -m unittest discover -s tests -p test_packing_refinement.py
```

It selects `.conda/docking`, sets `MMTBX_CCP4_MONOMER_LIB`, puts the engine on PATH and redacts output. Its first argument is the executable (`python`, for example), not a Python option. **Docking uses Apple GPU OpenCL; MPS is only the generator backend.** RDKit local minimization runs in the docking environment without launching GPU docking.

Compatibility has already passed for Meeko conversion/tether options, Molscrub, Reduce2 hydrogen addition, receptor preparation, AutoGrid and AutoDock-GPU's upstream fixture on the Apple M3 Pro. Those compatibility checks are distinct from TG2 native-pose validation.

A fresh checkout will not contain the ignored environments, engine, model weights, downloaded REINVENT source, grids or geostd data. They are present in this working installation. If the docking environment is missing, its documented recreation command is:

```sh
conda env create --prefix .conda/docking -f environment.docking.lock.yml
```

### R and database

R **4.5.0**. Verified packages: DBI **1.4.0**, duckdb **2.0.1**, jsonlite **2.0.0**, dplyr **1.1.4**, lintr **3.2.0**. `readr` is not installed and is unnecessary for the current phase; existing scripts largely use base R plus DBI/duckdb.

Database: `celiac.duckdb`. Verified current contents:

| Table/view | State |
|---|---|
| `tg2_measurements` | 17 human TG2 Ki measurements in nM; assay `CHEMBL6115455`, document `CHEMBL6114950`, target `CHEMBL2730` |
| `generated_candidates` | 55 imported generated structures with run/parent provenance |
| `candidate_filters` | 55 descriptor/filter records |
| `screening_candidates` | Screening view joining generated structures and filters |
| `docking_shortlist_evidence` | 8 verified shortlist/docking/strain/His335 rows for `deliverable_01` (6 unique products; 2 leads) |
| `portfolio_candidates` | Joined view linking `docking_shortlist_evidence` to `screening_candidates` and `tg2_measurements` |

Read-only inspections should use `DBI::dbConnect(duckdb::duckdb(shared_home = FALSE), dbdir = "celiac.duckdb", read_only = TRUE)` and disconnect afterward. `shared_home = FALSE` avoids persistent home-directory extension/storage messages. Route output through the privacy helper if a command might emit local paths.

Deliverable #1 integrates shortlist/docking/contact/strain/His335 evidence directly into `celiac.duckdb` (`docking_shortlist_evidence` and `portfolio_candidates`) without modifying any existing table.

## Repository structure

```text
README.md                         Detailed chronological methods/results
project-summary.md                This handoff; current state and next task
celiac.duckdb                     ChEMBL, generated candidates and screening
sql/fetch.sql                     Original measurement import
sql/version.sql                   Database version query
environment.yml                   Generation environment
environment.docking*.yml          Docking specification and pinned export
models/                           Pretrained checkpoint + provenance
scripts/common/                   Portable paths and output redaction
scripts/data/                     Data inspection/cleaning
scripts/seeds/                    Selection and timestamped input snapshots
scripts/generation/               Shared TOML preparation, sampling, import, viewing
scripts/screening/                Descriptors, filters and warhead classification
scripts/target/                   Target inspection/comparison
scripts/docking/                  Preparation, docking, diagnostics, refinement, reporting
runs/*.toml                       Shared phase configurations
runs/active_shortlist.json        Pointer to latest shortlist decision snapshot
runs/<generation timestamp>/     Saved inputs and phase-specific result directories
tools/docking/                    Active reference and toolchain provenance
tools/9BC2/                       Active Michael-adduct structure/preparation/validation
tools/2Q3Z/, tools/3S3J/          Historical DON preparation and diagnostic controls
tools/3S3P/, tools/3S3S/          Structural comparison material
tools/target_comparison/          Structure-comparison results
tools/AutoDock-GPU/, geostd/      Locally installed tool/data caches
tools/REINVENT4/                  Pinned generator source
tests/                            Scientific unit/artifact tests and R checks
```

Old user references such as `scripts/prepare_inputs.r` refer to scripts now organized by phase. Current seed entrypoint is `scripts/seeds/prepare_inputs.r`; candidate viewer is `scripts/generation/view_candidates.r`.

## Completed work and exact result locations

All current candidate experiments belong to generation run **`runs/2026-12-12_03-20-53.983620Z`**. The relative phase directories below are under that run. Each phase's `report.md` explains its limits; manifests and SHA-256 maps are authoritative for inputs and outputs. Earlier README “next” statements are chronological history, not the present queue.

| Completed phase | Directory beneath the generation run | Result |
|---|---|---|
| Seed selection / generation / import / filters | Run root | Six seeds saved as CSV/RDS/SMI plus RNG/data provenance; 60 generation attempts →55 valid distinct structures; all parent links and finite NLL checked. One seed-identical structure excluded →54 retained; 47 retained structures carry review flags. |
| Chemistry/adduct preparation and review | `docking_readiness/`; reviewed adduct run `adducts/2026-12-18_02-01-20.116738Z/reviews/2026-12-18_02-19-32.377243Z` | 39 carbonyl-Michael motif matches, 38 acrylamide-like, no DON-like structures. Cleared exploratory set: 16 candidates /21 variants /19 unique saturated adduct products; others deferred or on a separate-method route. |
| Exploratory candidate docking | `docking/2026-12-18_02-29-24.736389Z` | 950 searches; all reconstructed poses passed chemistry/geometry and severe-overlap screening. |
| Atom-level inspection / initial shortlist | Previous directory +`inspection/2026-12-18_02-55-20.144985Z` | 101 inspected poses and 28 cluster representatives; repaired-residue flags resolved to actual atom contacts. Initial shortlist: six products from 6/39, 12 and 53, retaining both adduct stereoisomers. |
| Original vs independently prepared inputs | `docking_followup/2026-12-18_04-29-53.507005Z` | 3,000 searches; substantial preparation/ranking/sampling sensitivity. Candidate 12 stereo 01 had the closest limited agreement, with a cutoff-sensitive relation to its pilot, not universal pose validation. |
| Finite ligand ensemble preparation | `docking_ensembles/2026-12-18_16-01-53.201425Z` | 32 new inputs +12 historical controls across six products /16 amide orbits. Two selected core representatives per orbit; finite ETKDG/MMFF panel, not exhaustive. |
| Balanced ensemble docking | `docking_ensemble_runs/2026-12-18_16-16-16.689977Z` | 3,000 candidate +250 native searches; all candidate QC passed. Only 53 stereo 01 shared the new leading family across both new core panels. Other five products remained geometry/sampling sensitive. |
| Glu329 tip sensitivity | `receptor_sensitivity/2026-12-18_16-53-07.740123Z` | 1,800 candidate +750 native searches under baseline /`mm_30` /`mp0`; native recovery 5/5 each, all candidate QC passed. Original Glu-contacting 6/39 and 53 stereo 02 pooled families disappeared under alternate tips. Stable alternatives were identified; 53 stereo 01 retained its pooled family and both stable core panels. |
| Strain / observed-atom contact audit | `strain_contacts/2026-12-18_20-14-47.261806Z` | 90 existing winners, 31 prepared/independent reference conformers including 24 fresh ETKDG conformers; no docking. Stable-panel median penalties: 6/39 core 02 18.6, 53 stereo 01 core 01 25.4, its core 02 39.3, 53 stereo 02 core 01 28.2 kcal/mol. |
| 6/39 bounded local refinement | `restrained_refinement/2026-12-18_21-22-33.554419Z` | 210 local minimizations; all converged. Primary 0.5 Å pocket/no-contact arm: 15/15 jointly feasible, median penalty 18.6→9.9 with Gln276 contact retained. At 1 Å unsteered only 5/15 retain contact; contact-guided controls are conditional constructions. |
| 6/39 re-preparation / paired redocking | `paired_redocking/2026-12-18_22-10-21.035466Z` | 2,250 GPU searches: 750 native +1,500 candidate. Native 5/5 each; refined family/contact top1 5/5,5/5,4/5; top5 family 5/5 throughout; unrefined top1 5/5 throughout. Median post-docking refined strain 15.4–15.5 vs about18.0 unrefined. |
| Updated shortlist | `shortlist_review/2026-12-18_22-42-01.772343Z` | Priority1: 6/39 stereo01 refined core02 Gln276 alternative. Priority2: 53 stereo01 core01 packing comparison. Other four products retained on review. Five tests passed, six review artifacts reproduced identically. |
| 53 bounded packing refinement | `packing_refinement/2026-12-18_22-48-03.938994Z` | 120 minimizations; all converged. Primary 15/15 feasible, median strain 25.39→16.71. Native pocket controls 5/5 per receptor. Ten tests passed; 13 scientific artifacts reproduced identically. |
| 53 paired redocking | `packing_redocking/2026-12-19_01-59-02.049796Z` | 2,250 GPU searches (fresh seeds `[6007, 6101, 6203, 6301, 6421]`). Native 5/5 each; 1,500/1,500 QC-valid; **5/5 clean top-1** across all 3 receptors and all 4 frozen references; 0 exceptions/rebuilt contacts/observed H-bonds. Refined median penalty ~20.2 vs ~25.4 unrefined (paired Δ −5.19). 46/46 outputs byte-for-byte identical; 11/11 tests passed. |
| Updated shortlist review | `shortlist_review/2026-12-19_02-31-23.812150Z` | Active pointer updated (`runs/active_shortlist.json`); frozen pre-53 snapshot untouched. Priority 1: `6/39` refined `core_02` (Gln276 H-bond; 1 `mp0` Glu329 exception). Priority 2: `53` refined `core_01` (co-lead packing validation; 0 exceptions). 18/18 shortlist tests passed; 6/6 outputs byte-for-byte identical. |
| 9BC2 His335 protonation sensitivity | `protonation_sensitivity/2026-12-19_03-32-24.922674Z` | 2,250 GPU searches (`HIP` +1 / `HID` 0 / `HIE` 0, fresh seeds `[7001, 7103, 7207, 7307, 7411]`). Native 5/5 each; 1,500/1,500 QC-valid; **5/5 clean top-1** for both leads across all 3 states; 0 exceptions; ≤0.11 kcal/mol median score shifts; 6/39 Gln276 H-bond 5/5 each. 47/47 outputs byte-for-byte identical; 7/7 tests passed. |
| **Latest: Deliverable #1** | **`deliverable/2026-12-19_04-41-20.061137Z`** | **Active pointer `runs/active_deliverable.json`. Added `docking_shortlist_evidence` table and `portfolio_candidates` view to `celiac.duckdb`. Exported 8 candidate rows (6 unique products; 3 rows for 2 validated leads), 2 representative 3D pose SDFs/views, CSV/SMI, report, and manifest. 10/10 files byte-for-byte identical.** |

The original 6/39 pooled Glu329-contacting family remains tip-sensitive. The current priority is its **core-02 Gln276 alternative**, not rehabilitation of the original global score winner. Candidate39 aliases candidate6 after saturation of the Michael acceptor; do not count it as an independent hit. Likewise, two core geometries of one product are not two compounds.

### Active target and historical validation decisions

The active reference is **9BC2**, a class-matched Michael thioether adduct; see [tools/docking/active_reference.json](tools/docking/active_reference.json). The original native benchmark is:

`tools/9BC2/validation/2026-12-18_01-01-17.165669Z/benchmark.json`

SHA-256: `2d82863112866163c0d593de4c9b5f4d57394ad3ac75de57058e04efbab2b98d`.

It passes **5/5**, including first-ranked ligand-heavy RMSD1.34–1.35 Å; the gate requires ≥4/5 seeds, top five, ≤2 Å. Preserve this benchmark and active pointer.

Earlier 3S3P structural concerns led to comparison with 2Q3Z. Historical DON docking initially recovered only1/5; amide, ranking, protonation, basin and anchored/mechanistic diagnostics followed. A receptor-map-only ranking improvement did **not** transfer to external 3S3J validation (1/5), so it was not adopted as a general candidate score. The carbonyl-Michael batch was instead routed to the class-matched, passing9BC2 branch. See [recovery investigation](tools/docking/recovery_review/report.md) and README history; do not restart DON debugging or force DON chemistry onto these candidates.

9BC2 uses protein chainA, inhibitor chainE/componentA1ALE, Cys277 SG attachment. Native inhibitor has50 heavy atoms; artificial cap adds CA/CB/SG at indices50/51/52. Native beta/alpha indices are16/17. Prepared receptor is dry, uses His335 HIP and Cys370/371 CYX. Side-chain repair used identity-matched2Q3Z/3S3J templates; missing whole loops were not fabricated. Glu329 CG is observed; its CD/OE1/OE2 tip is rebuilt. The alternate receptors change those three tip coordinates, not all observed receptor coordinates or charges/types. Some prepared observed atoms were repositioned/flipped, so “observed residue” is not equivalent to “original observed atom position.”

Shared source preparations/grids are recorded in `receptor_sensitivity/.../experiment.json` →`variants[].preparation_dir`; baseline is `tools/9BC2/redocking`, alternates are under that sensitivity run's `receptors/`. Reuse them instead of regenerating receptor/protonation/grid inputs.

## Current shortlist and limitations to retain

- **Priority1: `candidate_006_site_01_stereo_01` (aliases6/39), refined core02.** Observed-position ligand-N5→Gln276-OE1 donor geometry, bounded local strain reduction and paired redocking support. Frozen input geometry still matters. Initial refined penalty9.9 rebounded to about15.4–15.5 after search.
- **Priority2: `candidate_053_site_01_stereo_01`, core01.** Stronger agreement across tested new geometry panels/receptor tips. Original winners had no detected N/O H-bond; core01's within-product strain was lower than core02's. Its now-completed local refinement has not yet been tested by paired redocking.
- Hold6/39 stereo02 and both candidate12 stereoisomers for geometry/sampling review; hold53 stereo02 for receptor/strain review. These are not inactivity calls. Other initial catalog products were explicitly not reassessed by the latest shortlist review.
- **6/39 ranking exception:** `mp0`, refined input, seed5101: competing first pose is15.37 Å from the target family, loses Gln276, touches repaired Glu329 CD/OE2 and has32.46 kcal/mol strain. Target family is rank2, only0.06 kcal/mol behind, retaining contact and15.43 strain. The median paired refined-minus-control strain difference is−2.63, range−3.11 to+14.45 including this exception. Keep it in all summaries.
- Latest shortlist JSON/pointer is a frozen decision snapshot **before** the53 refinement test. README/latest refinement report document the newer evidence. Priorities have not been changed after that test; do not rewrite the old review in place.

## Latest 53 result: exact inputs, outputs and criteria

Directory: `runs/2026-12-12_03-20-53.983620Z/packing_refinement/2026-12-18_22-48-03.938994Z`.

Files:

- `refinement.json`: configuration, source hashes, all120 attempts, fixed reference energy, family references and failures (none).
- `refined_geometries.sdf` / `refinement_metrics.csv`: all candidate/native endpoints and metrics.
- `report.json` / `report.md`: qualification, median-baseline selection, input/output hashes and findings.
- `window_arm_summary.csv`, `receptor_summary.csv`, `hydrogen_bond_observations.csv`.
- `packing_refinement.pdf`, `refinement_summary.png`, `representative_overlay.png`.
- **`refined_representative.sdf` and `unrefined_matched_control.sdf`: immediate next-step inputs.**

Representative ID:

`candidate_053_site_01_stereo_01__core_01__baseline__seed_1511__window_0.5__pocket_no_contact`

It is the median-intrinsic-energy eligible baseline primary endpoint, not the lowest-energy endpoint or a selection on new hydrogen bonds. Both SDFs preserve candidate53 provenance and the fixed covalent frame. Ligand has35 heavy atoms; cap indices35/36/37 and ligand beta27 are fixed. For comparison, 6/39 has31 ligand heavy atoms, cap31/32/33 and beta1. Obtain graph/site mapping from the manifests rather than assuming identical indices between products.

The120 attempts comprise15 audited first-ranked candidate winners (five seeds1213/1301/1409/1511/1601 under three receptors) ×3 windows ×2 arms =90, plus15 recovered native poses ×2 arms at the primary window =30. Allowed arms: `position_only`, `pocket_no_contact`. There are no contact-force settings or steered/released arms.

The primary window is0.5 Å; sensitivities0.25 and1.0. The original-position tethers are soft, with0.05 Å evaluation allowance. Candidate success requires convergence, valid graph/true3D stereo, unchanged amide orbit/covalent frame, amide planar windows±5° (+0.1° evaluation tolerance), adjacent covalent angle within3° (+0.1° tolerance), original-grid containment, no severe intra-adduct/whole-pocket overlaps, **both** modeled-family RMSDs<2 Å, and intrinsic decrease>0.05 kcal/mol. At least4/5 successes and native pocket-control passes are required under every receptor. No H-bond enters qualification.

Both family references were frozen before optimization: the core01 baseline leader and the shared pooled baseline leader from the receptor-sensitivity experiment. RMSDs are symmetry-aware ligand-heavy, receptor-frame comparisons **without fitting**, excluding the artificial cap. Primary endpoints remain0.041–0.390 Å from the core01 reference and1.475–1.559 Å from the pooled reference.

Primary results:15/15 pass; median penalty25.389→16.705 kcal/mol; median paired decrease8.671, range3.274–9.343; residual penalties16.067–22.253. Maximum ligand-heavy movement0.532 Å, maximum pocket overlap0.516 Å (bumper target0.5, severe>1), maximum covalent-angle change3.001°. No primary repaired/repositioned-observed atom contacts. Native local controls pass5/5 per receptor. These controls start near the native pose and are position-bounded, so this is **not new native docking validation**.

Sensitivity: pocket arms15/15 jointly feasible at0.25 and1.0 Å too. Position-only0.25 Å: three movement failures. Position-only1.0 Å: nine severe pocket-overlap failures. They remain failures; no thresholds were relaxed.

A posthoc Asn333 ND2 donor→ligand atom5 acceptor geometry appears in4/5 baseline,2/5 mm_30 and3/5 mp0 endpoints. It does **not** meet ≥4/5 persistence under every receptor. It uses locally optimized explicit ligand H and prepared receptor H/acceptors; it was not a force or selection criterion. Do not describe53 as having a newly established persistent H-bond.

## Implementing the immediate next step

**What is still missing:** 53 Meeko preparation/frame/graph/geometry QA, GPU refined/control searches, fresh native controls and post-docking recovery/contact/strain analysis. Neither the next-phase TOML nor a packing-specific paired runner/report exists yet.

Suggested new files (names are proposed, not implemented commands):

- `runs/packing_redocking.toml`.
- `scripts/docking/redock_packing_pair.py` with `.r` entrypoint.
- `scripts/docking/report_packing_redocking.py` with `.r` entrypoint.
- Results under the existing generation run's `packing_redocking/<UTC timestamp>/`.

Implementation sequence:

1. Verify the53 `refinement.json`/`report.json` hashes, `primary_passed`, both SDFs, source audit and existing native benchmark. Use53's product/amide mapping from source manifests and its frozen sampled reference, **88.05510735267008 kcal/mol**. The6/39 reference is34.98117339641606; do not substitute it or recompute a more favorable pool.
2. Reuse the shape of `redock_refined_pair.py` and `glu329_sensitivity.py::run_job/native_gate`. Keep the earlier scripts unchanged because completed experiments hash them. **`prepare_case()` currently requires N5→Gln276 OE1**, and `report_paired_redocking.py` counts that same6/39-specific contact. A config-only change would misapply the biology or reject53. Implement packing-family QA without an obligatory H-bond; audit any actual polar contacts separately.
3. Re-prepare both inputs using the same Meeko unique Cys tether / rigid-amide policy. Check identical graph/true stereo, charges/types/torsion definitions, preserved input geometry, full receptor-frame mapping and covalent geometry. Meeko rotated both6/39 inputs during tether alignment; only a proper uniform rigid transform was allowed to restore the frame after an all-heavy internal fit<0.001 Å. Final6/39 frame errors were≤0.0013 Å. Reuse `rigid_fit()`/`match_frame()` thoughtfully for53; reject internal distortion/reflection instead of fitting it away. Inspect optimized prepared contacts and ensure no severe full-pocket/Cys277 overlap. Preparation helper score placeholders must be discarded, never presented as docking scores.
4. Freeze five distinct paired search seeds unused for53's source experiment. Share them across both inputs and all three existing receptor variants. Match6/39's budget: **50 searches/input/seed/receptor**. With native controls50/seed/receptor this is45 jobs, **2,250 searches**:1,500 candidate +750 native. Keep original AutoDock-GPU score, maps, protonation and search limits. Ordinary stochastic torsion search, no prior-population loading or position/H-bond restraints. Estimate from6/39: about25–30 minutes for searches plus analysis;53 runtime is not measured yet.
5. Run native controls with the original ≥4/5 top-five ≤2 Å gate. Stop for baseline native failure; exclude failed alternates without replacing/tuning them. Require actual Apple M3 Pro GPU execution. `run_job()` already checks that device, hashes raw outputs and supports skipping completed verified jobs.
6. Analyze **all** candidate raw poses: graph/stereo, cap anchors, covalent distance, rigid amides, grid bounds, full-pocket/Cys277 overlaps. Report separate per-input/per-receptor top1, top5 and any-clean-raw recovery at the existing2 Å family cutoff. Use a common checked family reference and retain the original core01/pooled references as explicit sensitivity checks; freeze the definition before examining results. Do not infer sampling failure from a family merely falling below rank5. Preserve competing winners and raw-family witness score gaps.
7. On winners/top-five/family witnesses, audit actual docked polar H, observed vs repaired/repositioned atoms and **post-docking H-only MMFF strain with every heavy atom fixed**, against the same53 sampled reference. Keep winning-pose and target-family-witness strain separate if another family wins. The posthoc Asn333 contact is an observation, not a gate. This will establish how much of the16.7 local strain improvement survives actual search.
8. Add focused numerical/artifact tests, verify source/raw/output hashes, privacy and ignored raw logs, inspect figures, and reproduce analysis-only scientific artifacts. Update README and, when warranted, create a new shortlist-review snapshot; preserve the old one. Report findings before deciding on further modeling.

Shared search settings (`runs/redocking.toml`):50 runs,2,500,000 evaluations,42,000 generations,population150,local-search iterations300, heuristics/autostop disabled. Existing candidate QC (`runs/candidate_docking.toml`):2 Å distinct clustering/top5; severe overlap>1 Å; anchor movement≤0.01 Å, covalent-bond change≤0.03 Å, rigid-amide change≤1°. Original native seeds11/23/37/53/71;6/39 paired seeds5003/5101/5209/5303/5413. New53 seed choice must be explicit; different seeds/budgets must not be disguised as a matched head-to-head comparison.

## Scientific and implementation pitfalls

- Fresh search seeds do not regenerate frozen ring/bond/amide geometry. “Independent recovery” here means fresh stochastic search conditional on input geometry, not experimental candidate-pose accuracy or independent full geometry generation.
- Normalize only spurious cage stereotags; preserve true covalent stereochemistry. Existing helper: `report_shortlist_followup.comparison_context`. Use complete graph symmetry / jointly valid amide-assignment orbits, not independent branch flips that create invalid duplicate mappings.
- Docking/internal AD4 terms are not isolated ligand self-energy. The separate capped-adduct MMFF94 diagnostic uses dielectric1, regenerated/optimized H and fixed heavy atoms. Fresh unconstrained force fields exclude restraint objectives from intrinsic energy.
- Product references are finite sampled minima, not global minima. Do not add MMFF strain to docking scores, convert either to affinity, or subtract raw cross-product energies to rank potency. Local53 strain16.7 and post-docking6/39 strain15.4–15.5 are different experimental stages as well as different chemical reference systems.
- Objective-minus-fresh-MMFF residuals can be negative by less than0.001 kcal/mol due to numerical evaluation differences. They were retained as diagnostics, not interpreted as physical restraint or receptor energies.
- “Observed-position contact” means the specific heavy atom matches its original9BC2 coordinate within the helper's tolerance. It is not guaranteed by residue identity, and prepared receptor hydrogens are not experimentally observed H coordinates.
- Contact geometry: D–A≤3.5 Å,H–A≤2.6 Å,D–H–A≥120°. Heavy-atom proximity uses4 Å; that fraction is not SASA. More packing contacts or absent detected H-bonds alone establish neither activity nor inactivity.
- Prior tests have caught false cage tags, amide mapping and receptor-frame issues. Do not bypass chemistry/frame QA to improve a recovery count. Keep the predeclared4/5 gate and failures visible.

## Verification and useful commands

Most recent completed validation: `test_packing_refinement.py` **10 tests passed** (no-steering force semantics, exact protocol, raw-source numerical replay, fixed-frame family metric, complete120 matrix, covalent/movement rejection, energy closure, independent exported geometry, median/provenance-preserving pair, posthoc contact counts). All13 scientific files reproduced byte-for-byte on report-only rerun. Privacy scan found no exposed user paths; report links resolve; `git diff --check` passed.

Earlier6/39 paired validation:10 focused tests,47 scientific files identical on analysis rerun. Shortlist review:5 tests,6 artifacts identical. These are phase-specific checks, not a claim that every historical repository test was rerun recently.

Read-only/reanalysis commands (no new search or minimization):

```sh
Rscript scripts/docking/report_packing_refinement.r runs/2026-12-12_03-20-53.983620Z/packing_refinement/2026-12-18_22-48-03.938994Z
Rscript scripts/docking/report_paired_redocking.r runs/2026-12-12_03-20-53.983620Z/paired_redocking/2026-12-18_22-10-21.035466Z
bash scripts/docking/run.sh python -m unittest discover -s tests -p test_packing_refinement.py
bash scripts/docking/run.sh python -m unittest discover -s tests -p 'test_paired_redocking*.py'
bash scripts/docking/run.sh python -m unittest discover -s tests -p test_shortlist_review.py
```

`refine_packing.r` starts a **new**120-minimization experiment; it is not required to continue. `redock_refined_pair.r` starts the existing **6/39** experiment; it does not perform the missing53 task. `review_shortlist.r` starts a new review and updates the active pointer; its currently frozen sources predate the53 refinement, so it does not automatically incorporate that new evidence. Treat report reruns as writes to derived artifacts; verify hashes afterward, especially if a producer/report script was changed.

**Checkpoint status: Deliverable #1 is complete and verified (`runs/active_deliverable.json`). Next step when resuming: commit this checkpoint, investigate a held product (`candidate_053_site_01_stereo_02` or `candidate_012_*`), or expand Mol2Mol generation beyond the initial 60 attempts.**
