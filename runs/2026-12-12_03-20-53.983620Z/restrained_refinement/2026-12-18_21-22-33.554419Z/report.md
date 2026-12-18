# Restrained refinement of 6/39 stereo 01 core 02

The primary local feasibility criterion passed. With a 0.5 Å flat-bottom movement window and **no Gln276 contact restraint**, the median capped-adduct MMFF penalty changed from **18.6 to 9.9 kcal/mol** (median decrease 8.6). This establishes nearby compatible lower-deformation geometries in this model.

| Receptor | Primary joint-feasible endpoints | Native local geometry controls |
|---|---:|---:|
| baseline | 5/5 | 5/5 |
| mm_30 | 5/5 | 5/5 |
| mp0 | 5/5 | 5/5 |

Primary refined reference penalties span 9.5–14.3 kcal/mol. Energy decreases span 4.5–9.1. Heavy-atom pose RMSD from the original is 0.370–0.441 Å without fitting. The largest individual movement is 0.546 Å, within the predeclared 0.55 Å evaluation allowance; the nominal 0.5 Å window is a soft restraint, not a hard displacement bound.

The refined geometric Gln276 contact has N–O distances 2.65–3.37 Å, H–O distances 1.65–2.37 Å and N–H–O angles 166.2–169.2°. These are optimized explicit hydrogen coordinates, evaluated with the original ≤3.5 Å / ≤2.6 Å / ≥120° criteria against observed-position Gln276 OE1.

## Preset controls and sensitivity

| Window (Å) | Arm | Converged | Geometry passed | Contact retained | Joint feasible | Median energy decrease (kcal/mol) |
|---:|---|---:|---:|---:|---:|---:|
| 0.25 | position_only | 15/15 | 15/15 | 15/15 | 15/15 | 7.59 |
| 0.25 | pocket_no_contact | 15/15 | 15/15 | 15/15 | 15/15 | 7.01 |
| 0.25 | pocket_contact | 15/15 | 15/15 | 15/15 | 14/15 | 6.93 |
| 0.25 | contact_then_release | 15/15 | 15/15 | 15/15 | 15/15 | 7.16 |
| 0.5 | position_only | 15/15 | 6/15 | 15/15 | 6/15 | 9.17 |
| 0.5 | pocket_no_contact | 15/15 | 15/15 | 15/15 | 15/15 | 8.64 |
| 0.5 | pocket_contact | 15/15 | 15/15 | 15/15 | 15/15 | 8.72 |
| 0.5 | contact_then_release | 15/15 | 15/15 | 15/15 | 15/15 | 8.77 |
| 1.0 | position_only | 15/15 | 15/15 | 1/15 | 1/15 | 10.81 |
| 1.0 | pocket_no_contact | 15/15 | 15/15 | 5/15 | 5/15 | 10.21 |
| 1.0 | pocket_contact | 15/15 | 15/15 | 15/15 | 15/15 | 10.24 |
| 1.0 | contact_then_release | 15/15 | 15/15 | 11/15 | 11/15 | 10.24 |

The primary window was set to 0.5 Å before execution. The 0.25 and 1.0 Å windows are sensitivity arms. The wider unsteered pocket arm retains the contact in only 5/15 endpoints; contact steering reaches 15/15, and subsequent removal retains it in 11/15. This is bounded local feasibility, not evidence that the contact is a preferred unrestricted minimum. The contact-steered endpoints are conditional constructions and are reported separately from the primary no-contact-restraint result.

Nine position-only 0.5 Å endpoints exceed the predeclared displacement allowance by up to approximately 0.002 Å and remain geometry failures. One contact-steered 0.25 Å endpoint raises intrinsic MMFF energy by approximately 0.38 kcal/mol despite satisfying geometry/contact checks and is not counted as joint feasible. No displacement tolerance or success criterion was loosened after observing these results.

## What was optimized

All 15 existing 6/39 core-02 winners (five paired seeds under three receptor tips) were used. The candidate matrix has four arms × three windows = 180 refinements. Fifteen already-recovered native poses receive position-only and pocket/no-contact tests at the primary window, adding 30 local controls. All 210 minimizations converged. No random docking search, protein movement, protonation change or new conformer generation was performed.

The intrinsic objective is vacuum MMFF94 in the unchanged cysteine-capped adduct. Fixed virtual protein heavy atoms supply one-sided distance bumpers targeting at most 0.5 Å van der Waals overlap; they supply no attractive protein interaction energy or solvent model. Original-position virtual tethers define each movement window. Contact release always refers back to the original docked coordinates, preventing cumulative drift. The contact arm adds guard-banded N–O/H–O/angle windows; those terms are absent from the primary and release arms. [RDKit constraint API](https://www.rdkit.org/docs/source/rdkit.ForceField.rdForceField.html), [extra-point tether example](https://github.com/rdkit/rdkit/blob/master/rdkit/Chem/AllChem.py).

Cys CA/CB/SG and the ligand beta carbon are fixed, preserving the S–C bond vector. The adjacent S–beta–alpha angle remains within 3° plus a 0.1° evaluation tolerance. Candidate amides retain their original assignment and canonical planar windows ±5°; native controls preserve their existing amide angles within ±5°, including their initially nonplanar/cis geometry. Full graph/3D stereochemistry, original-grid containment, movement bounds and whole-pocket/adduct severe-overlap screens are evaluated independently after minimization. The severe-overlap criterion remains >1 Å, separate from the tighter 0.5 Å bumper target.

Fresh unconstrained MMFF evaluations report intrinsic energy and the previous sampled reference is held fixed. Constraint objectives are not added to docking scores or interpreted as binding energy. Objective-minus-rebuilt-MMFF values are retained as diagnostic residuals, including one tiny negative residual below 0.001 kcal/mol. Local minimizers can reach different basins; arm energy differences are not isolated contact or pocket interaction energies.

The native controls check local chemical and geometric behavior: their placement is already near the observed pose and retained by positional restraints. They do not constitute a new docking validation or independent binding prediction. Likewise, the successful candidate result is conditional on the local movement bounds, fixed pocket and capped force-field model. The remaining approximately 10 kcal/mol reference-relative burden is not a potency estimate.

## Reviewable paired export

Selected **candidate_006_site_01_stereo_01__core_02__baseline__seed_1511__window_0.5__pocket_no_contact** by median intrinsic energy among joint-feasible baseline primary endpoints, rather than choosing the lowest-energy endpoint. Both exported molecules retain candidate-6/39 aliases. The refined and matched original heavy-geometry SDFs share the fixed covalent frame.

[Refined representative](refined_representative.sdf) · [Unrefined matched control](unrefined_matched_control.sdf)

These SDFs still need Meeko preparation and independent graph/frame/contact QA before docking. No docking score has been assigned to the refined geometry.

[All 210 attempts](refinement_metrics.csv) · [Window/arm controls](window_arm_summary.csv) · [Paired receptor summaries](paired_receptor_summary.csv) · [Native local controls](native_geometry_controls.csv) · [Figures](restrained_refinement.pdf) · [Raw geometries](refined_geometries.sdf) · [Provenance](refinement.json)

**Next step: re-prepare and redock the refined representative alongside its unrefined matched control and native controls to test whether the lower-deformation Gln276 family is recovered independently.**
