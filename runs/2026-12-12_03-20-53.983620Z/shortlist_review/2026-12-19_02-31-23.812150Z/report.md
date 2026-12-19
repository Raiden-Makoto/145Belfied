# Updated pose-validation shortlist (post-53 paired redocking)

**Priority 1 (`primary_pose_validation`): 6/39 stereo 01, refined core 02. Priority 2 (`co_lead_packing_validation`): candidate 53 stereo 01, refined core 01.** Candidate 39 aliases the same saturated adduct as 6; it is not another hit. Both leads now have equal-budget fresh-seed paired redocking (50 searches/seed/input across `baseline`, `mm_30`, and `mp0`, with 5/5 native recovery under every receptor). These represent complementary pose-validation hypotheses (polar contact vs packing robustness), not a potency or efficacy ranking.

| Family / input | Budget (runs/seed) | Clean top1 seeds: baseline / mm_30 / mp0 | Observed N/O H-bonds | Median MMFF penalty by receptor, kcal/mol |
|---|---:|---|---|---|
| 6/39 / core_02_refined | 50 | 5/5 / 5/5 / 4/5 | Gln276: 5/5 / 5/5 / 4/5 | 15.45 / 15.43 / 15.43 |
| 6/39 / core_02_unrefined | 50 | 5/5 / 5/5 / 5/5 | Gln276: 5/5 / 5/5 / 5/5 | 18.01 / 17.95 / 18.01 |
| 53 stereo 01 / core_01_refined | 50 | 5/5 / 5/5 / 5/5 | None detected (0/5 each) | 20.24 / 20.24 / 20.17 |
| 53 stereo 01 / core_01_unrefined | 50 | 5/5 / 5/5 / 5/5 | None detected (0/5 each) | 25.42 / 25.42 / 25.41 |
| 53 stereo 01 / core_02 (held control) | 20 | 5/5 / 5/5 / 5/5 | None detected (0/5 each) | 40.14 / 39.56 / 38.12 |

All five panels recover their respective modeled family in top-five distinct poses in 5/5 seeds under every receptor, with zero severe-overlap winners. Native controls pass 5/5 under every receptor in all source experiments.

## Complementary lead evidence

- **Priority 1 — 6/39 stereo 01, refined core 02 (polar-contact hypothesis):** the only shortlisted product with a persistent observed-position directional hydrogen bond (`N5->Gln276 OE1`, 5/5, 5/5, 4/5). Paired refined-minus-control post-docking MMFF penalty delta is median **-2.63 kcal/mol** (range -3.11 to 14.45). Median refined penalty rebounds from 9.88 to about 15.4–15.5 kcal/mol versus ~18.0 unrefined. One ranking exception remains: `mp0` refined seed 5101 contacts repaired Glu329 `CD`/`OE2` (penalty 32.46 kcal/mol) and displaces the Gln276 target family to distinct rank 2, only 0.06 kcal/mol behind (penalty 15.43 kcal/mol). The original pooled Glu329-contacting family remains tip-sensitive.
- **Priority 2 — 53 stereo 01, refined core 01 (co-lead packing hypothesis):** equal-budget paired redocking passes **5/5, 5/5, 5/5** clean first-ranked recovery across all three receptors and all four frozen references (`target_refined`, `unrefined_control`, `core01`, `shared_pooled`), with zero ranking exceptions, zero severe overlaps, and zero template-repaired or repositioned-observed atom contacts across all 30 winners. It also retains `finite_panel_agreement` across both new ensemble core panels. Paired refined-minus-control MMFF penalty delta is median **-5.19 kcal/mol** (range -5.61 to -4.50), with refined penalty rebounding from 16.22 to ~20.2 kcal/mol versus ~25.4 unrefined. Zero observed-position N/O H-bonds were detected across all 30 docked winners; the posthoc Asn333 contact seen after local refinement did not survive fresh-seed docking.

## Evidence limits

- Both paired redocking experiments use **50 searches/seed/input/receptor**, with **distinct five-seed sets** (`[5003, 5101, 5209, 5303, 5413]` for 6/39; `[6007, 6101, 6203, 6301, 6421]` for 53). Held `53 stereo 01 core 02` uses the earlier sensitivity budget of 20 searches/seed (`[1213, 1301, 1409, 1511, 1601]`) and remains a geometry control, not an additional compound.
- Post-docking MMFF94 penalties optimize hydrogens only with every docked heavy atom fixed, using **separate product-specific finite sampled references** (`34.98 kcal/mol` for 6/39 vs `88.06 kcal/mol` for 53). Cross-product energy differences are **not** binding-energy differences and are never combined with docking scores.
- Both recovery tests remain conditional on frozen pose-derived ring, bond, and amide geometry; fresh search seeds do not establish experimental binding poses, reaction kinetics, selectivity, solvent/entropy effects, or clinical efficacy.
- Absence of detected N/O hydrogen bonds for 53 does not imply weak binding or inactivity.

## Remaining shortlist products and lineage

6/39 stereo 02 and both candidate-12 stereoisomers remain on geometry/sampling review. Candidate 53 stereo 02 remains on receptor/strain review. Other original catalog products remain un-reassessed. The frozen pre-53 review snapshot (`2026-12-18_22-42-01.772343Z`) is preserved unchanged.

[Current machine-readable shortlist](shortlist.json) · [Per-receptor comparison](comparison.csv) · [All six product decisions](decisions.csv)

**Next step: Export the reproducible portfolio candidate deliverable linking celiac.duckdb parent assay and generation provenance with the validated docking, contact, and strain evidence for the two equal-budget validated leads (6/39 stereo 01 refined core 02 and 53 stereo 01 refined core 01); optionally run a His335 protonation sensitivity check on 9BC2 before experimental assay handoff.**

## Source evidence

[Previous frozen review](../2026-12-18_22-42-01.772343Z/report.md) · [6/39 paired redocking](../../paired_redocking/2026-12-18_22-10-21.035466Z/report.md) · [53 local packing refinement](../../packing_refinement/2026-12-18_22-48-03.938994Z/report.md) · [53 paired redocking](../../packing_redocking/2026-12-19_01-59-02.049796Z/report.md) · [Strain/contact audit](../../strain_contacts/2026-12-18_20-14-47.261806Z/report.md) · [Glu329 comparison](../../receptor_sensitivity/2026-12-18_16-53-07.740123Z/report.md) · [Balanced input ensemble](../../docking_ensemble_runs/2026-12-18_16-16-16.689977Z/report.md)
