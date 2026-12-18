# Updated pose-validation shortlist

**Priority 1: recovered 6/39 stereo 01 core 02. Priority 2: candidate 53 stereo 01 core 01 as the packing comparison.** Candidate 39 aliases the same saturated adduct as 6; it is not another hit. These are computational follow-up priorities, not potency or efficacy rankings.

| Family / input | First-ranked family seeds: baseline / mm_30 / mp0 | N/O hydrogen-bond evidence | Median MMFF penalty by receptor, kcal/mol |
|---|---|---|---|
| 6/39 / core_02_refined | 5/5 / 5/5 / 4/5 | Gln276: 5/5 / 5/5 / 4/5 | 15.45 / 15.43 / 15.43 |
| 6/39 / core_02_unrefined | 5/5 / 5/5 / 5/5 | Gln276: 5/5 / 5/5 / 5/5 | 18.01 / 17.95 / 18.01 |
| 53 stereo 01 / core_01 | 5/5 / 5/5 / 5/5 | None detected in these winners | 25.38 / 25.39 / 25.39 |
| 53 stereo 01 / core_02 | 5/5 / 5/5 / 5/5 | None detected in these winners | 40.14 / 39.56 / 38.12 |

All four input panels recover their respective modeled family in the top five in 5/5 seeds under each receptor, and have zero severe-overlap winners. Native controls pass 5/5 under every receptor in both source experiments. The 53 ensemble also supports the shared new leading family in 5/5 seeds from each new geometry panel. Its two geometries are one product, not two hits.

## Why this priority

6/39 supplies a persistent observed-position N5→Gln276 OE1 donor geometry, demonstrated bounded strain reduction without a contact restraint, and fresh-seed refined/control recovery. Its recovered median deformation remains material (about 15.4–15.5 kcal/mol), up from 9.9 after local refinement. The matched unrefined medians remain about 18.0. This priority concerns the Gln276 alternative; the original pooled Glu329-contacting family remains tip-sensitive. Across all 15 paired winners the median refined-minus-control difference is −2.63 kcal/mol, with a range −3.11 to +14.45 because the competing mode is retained.

The mp0 refined seed 5101 winner loses Gln276, contacts repaired Glu329 CD/OE2, and has a 32.46 kcal/mol penalty. The family remains at rank two, only 0.06 kcal/mol behind, with contact retained and a 15.43 kcal/mol penalty. This is ranking sensitivity; it prevents claiming universal first-ranked recovery. The other 14 refined winners and all 15 unrefined winners have no repaired or repositioned-observed atom contacts.

53 stereo 01 has the stronger finite agreement across the two independently prepared new core panels and receptor tips. Core 01 has about 25.4 kcal/mol deformation versus 39.3 for core 02, using the same within-product reference. Retain core 01 as the lower-burden packing comparison and hold core 02 as a geometry control. Its observed-atom contact coverage is about 74% for core 01 and 89% for core 02, with no repaired/modified contacts among their 30 winners. More contact coverage does not outweigh the deformation diagnostic or establish stronger binding; absence of detected N/O hydrogen bonds does not establish weak binding.

## Evidence limits

The 6/39 paired run uses five fresh seeds ×50 searches per input/receptor. The 53 receptor comparison uses a different five-seed set ×20 searches per input/receptor. No equal-budget head-to-head or refined/control redocking exists for 53. Recovery references are modeled families with frozen pose-derived geometry; 6/39 does not acquire geometry independence from fresh search seeds. Results describe finite panels, not confidence intervals or biological replicates.

All penalties use hydrogen-only optimization with every docked heavy atom fixed, the same MMFF94 capped-adduct protocol, and product-specific finite sampled references. A cross-product difference is not a binding-energy difference; no raw MMFF or docking scores are subtracted between compounds or combined into a rank score. Pocket contacts use original docked coordinates/polar H and original-position provenance. Coverage within 4 Å is not SASA. Solvent, entropy, kinetics, biochemical potency and efficacy remain unmeasured.

## Remaining shortlist products

6/39 stereo 02 and both candidate-12 stereoisomers remain on geometry/sampling review, following the balanced ensemble. Candidate 53 stereo 02 remains on receptor/strain review: its original family was tip-sensitive and the stable alternative still has material strain. These are holds, not inactivity calls. Other original catalog products have not been reassessed here. Earlier inspection and docking snapshots remain the historical evidence; this timestamped shortlist and the active pointer record the new priorities.

[Current machine-readable shortlist](shortlist.json) · [Per-receptor comparison](comparison.csv) · [All six product decisions](decisions.csv)

**Next step: Run the same bounded, pocket-aware refinement feasibility test on candidate 53 stereo 01 core 01, without a hydrogen-bond target, checking deformation reduction, covalent geometry, pocket clashes and preservation of its recovered family before any matched redocking.**

## Source evidence

[Fresh refined/control recovery](../../paired_redocking/2026-12-18_22-10-21.035466Z/report.md) · [Strain/contact audit](../../strain_contacts/2026-12-18_20-14-47.261806Z/report.md) · [Glu329 comparison](../../receptor_sensitivity/2026-12-18_16-53-07.740123Z/report.md) · [Balanced input ensemble](../../docking_ensemble_runs/2026-12-18_16-16-16.689977Z/report.md)
