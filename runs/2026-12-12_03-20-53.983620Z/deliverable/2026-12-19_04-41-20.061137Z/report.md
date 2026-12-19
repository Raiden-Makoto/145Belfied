# TG2Scout Deliverable #1 — Reproducible Candidate Package (`deliverable_01`)

Generation run: `2026-12-12_03-20-53.983620Z` · Target: human TG2 Michael-adduct complex **`9BC2`** (native gate 5/5 top-five and top-1 (1.34-1.35 A)).
This deliverable joins `celiac.duckdb` parent assay measurements, pretrained Mol2Mol generation metrics, RDKit descriptors/flags, and verified 9BC2 docking, strain, Glu329 sensitivity, and His335 protonation sensitivity evidence in **separate columns** (no composite score; no new docking or minimization performed).

## Validated leads (2 unique adducts; 3 candidate rows including 6/39 alias)

| Priority | Product (candidate idx) | Parent ChEMBL | Parent Ki | Gen NLL | Tanimoto | MW / cLogP / Flags | Glu329 clean top1 (base / mm_30 / mp0) | His335 clean top1 (HIP / HID / HIE) | Post-docking MMFF penalty kcal/mol (Δ vs control) |
|---:|---|---|---:|---:|---:|---|---|---|---|
| 1 | `candidate_006_site_01_stereo_01` (idx  6) | CHEMBL6149222 | 112000.0 nM | 5.61 | 0.862 | 427.6 / 2.74 / brenk | 5/5 / 5/5 / 4/5 | 5/5 / 5/5 / 5/5 | 15.45 (Δ -2.63) |
| 1 | `candidate_006_site_01_stereo_01` (idx 39, alias) | CHEMBL6149222 | 112000.0 nM | 6.02 | 0.862 | 427.6 / 2.74 / brenk | 5/5 / 5/5 / 4/5 | 5/5 / 5/5 / 5/5 | 15.45 (Δ -2.63) |
| 2 | `candidate_053_site_01_stereo_01` (idx 53) | CHEMBL6160356 | 19000.0 nM | 10.80 | 0.705 | 542.5 / 4.20 / brenk | 5/5 / 5/5 / 5/5 | 5/5 / 5/5 / 5/5 | 20.24 (Δ -5.19) |

### Lead details, contacts, and exceptions

- **Priority 1 — `candidate_006_site_01_stereo_01` (candidates 6 & 39 share the same saturated adduct; `core_02_refined`):**
  - Observed-position directional H-bond: **`N5 -> Gln276 OE1`** (5/5, 5/5, 4/5 across Glu329 variants; 5/5, 5/5, 5/5 across His335 `HIP`/`HID`/`HIE`). His335 ≤4 Å contacts: 0/5.
  - Exception retained: `mp0` refined seed 5101 contacts repaired Glu329 `CD`/`OE2` (penalty 32.46 kcal/mol), displacing the Gln276 target family to distinct rank 2 (+0.06 kcal/mol, penalty 15.43 kcal/mol).
  - Representative baseline pose: [priority1_6_39_stereo01_core02_refined_baseline_leader.sdf](poses/priority1_6_39_stereo01_core02_refined_baseline_leader.sdf) · [orthographic view](views/priority1_6_39_baseline.png).
- **Priority 2 — `candidate_053_site_01_stereo_01` (candidate 53; `core_01_refined`):**
  - Clean first-ranked recovery **5/5** across all three Glu329 variants, all four frozen family references (`target_refined`, `unrefined_control`, `core01`, `shared_pooled`), and all three His335 states (`HIP`/`HID`/`HIE`), with **zero ranking exceptions or rebuilt-atom contacts**.
  - Contacts: His335 ≤4 Å packing contact in 5/5 seeds (0/5 H-bond); zero observed-position N/O H-bonds detected across all docked winners.
  - Representative baseline pose: [priority2_53_stereo01_core01_refined_baseline_leader.sdf](poses/priority2_53_stereo01_core01_refined_baseline_leader.sdf) · [orthographic view](views/priority2_53_baseline.png).

## Held shortlist products (4 unique products; 5 candidate rows)

| Product (candidate idx) | Parent ChEMBL | Decision role | Ensemble assessment | Rationale |
|---|---|---|---|---|
| `candidate_006_site_01_stereo_02` (idx  6) | CHEMBL6149222 | hold_geometry_sampling_review | geometry_or_sampling_sensitive | Completed balanced ensemble reports geometry/sampling sensitivity; this comparison adds no new targeted recovery, contact or strain evidence for this product. |
| `candidate_006_site_01_stereo_02` (idx 39) | CHEMBL6149222 | hold_geometry_sampling_review | geometry_or_sampling_sensitive | Completed balanced ensemble reports geometry/sampling sensitivity; this comparison adds no new targeted recovery, contact or strain evidence for this product. |
| `candidate_012_site_01_stereo_01` (idx 12) | CHEMBL6149222 | hold_geometry_sampling_review | geometry_or_sampling_sensitive | Completed balanced ensemble reports geometry/sampling sensitivity; this comparison adds no new targeted recovery, contact or strain evidence for this product. |
| `candidate_012_site_01_stereo_02` (idx 12) | CHEMBL6149222 | hold_geometry_sampling_review | geometry_or_sampling_sensitive | Completed balanced ensemble reports geometry/sampling sensitivity; this comparison adds no new targeted recovery, contact or strain evidence for this product. |
| `candidate_053_site_01_stereo_02` (idx 53) | CHEMBL6160356 | hold_receptor_and_strain_review | geometry_or_sampling_sensitive | Original pooled family is Glu329-tip sensitive; its stable alternative core 01 retains a material deformation burden. |

## Scope, QC, and scientific limits

- **His335 protonation check:** native gates `HIP` 5/5 (passed), `HID` 5/5 (passed), `HIE` 5/5 (passed); 1500/1500 valid overlap-free poses; 0 exceptions.
- **Catalog scope:** 8 candidate rows covering 6 unique shortlisted products; 13 other initial catalog products were not reassessed in this deliverable.
- **Non-comparability:** MMFF94 penalties use separate product-specific finite sampled references (`34.98 kcal/mol` for 6/39 vs `88.06 kcal/mol` for 53). They are never subtracted across compounds or added to docking scores.
- **Evidence boundary:** All poses are geometry-conditional computational hypotheses on a dry, static receptor with frozen pose-derived ring/amide geometry. Biochemical TG2 gluten-deamidation assays are required to measure activity, kinetics, selectivity, or therapeutic benefit. Existing Brenk review flags reflect intentional covalent/reactive chemistry review items, not established toxicity.

## Query in DuckDB

```sql
SELECT priority, product_id, candidate_index, parent_molecule_chembl_id,
       parent_standard_value, generation_nll, glu329_clean_top1,
       his335_clean_top1, post_docking_penalty_baseline_median_kcal_mol
FROM portfolio_candidates
ORDER BY priority NULLS LAST, product_id, candidate_index;
```

## Package files and upstream reports

- Package: [deliverable_candidates.csv](deliverable_candidates.csv) · [deliverable_leads.csv](deliverable_leads.csv) · [deliverable_leads.smi](deliverable_leads.smi) · [deliverable.json](deliverable.json)
- Upstream: [Active shortlist](../../shortlist_review/2026-12-19_02-31-23.812150Z/shortlist.json) · [6/39 paired redocking](../../paired_redocking/2026-12-18_22-10-21.035466Z/report.md) · [53 paired redocking](../../packing_redocking/2026-12-19_01-59-02.049796Z/report.md) · [His335 sensitivity](../../protonation_sensitivity/2026-12-19_03-32-24.922674Z/report.md)

