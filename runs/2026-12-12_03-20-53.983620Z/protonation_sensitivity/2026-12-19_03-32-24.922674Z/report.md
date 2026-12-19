# 9BC2 His335 protonation sensitivity (HIP / HID / HIE)

Executed **2250 searches** across three His335 protonation states (`HIP` +1 baseline, neutral `HID`, neutral `HIE`), using the exact prepared refined inputs for both validated leads and five fresh paired seeds (`[7001, 7103, 7207, 7307, 7411]`). Only His335 protonation, atom types, partial charges, and AutoGrid maps changed; all other receptor atoms and all 10 His335 heavy-atom coordinates stayed identical (`0.0 Å` shift).

| His335 state | Formal charge | Native top-five / top-1 recovery | Gate |
|---|---:|---|---|
| HIP | +1 | 5/5 / 5/5 | passed |
| HID | +0 | 5/5 / 5/5 | passed |
| HIE | +0 | 5/5 / 5/5 | passed |

Candidate QC: 1500/1500 chemistry/geometry valid; 1500/1500 also pass the severe-overlap screen.

## Lead recovery, contacts, and post-docking MMFF strain

| Lead | State | Target top1 / top5 | Clean top1 | Gln276 top1 | His335 <=4 Å / H-bond | Winner MMFF penalty median [range], kcal/mol |
|---|---|---|---|---:|---|---|
| lead_6_39_refined | HIP | 5/5 / 5/5 | 5/5 | 5/5 | 0/5 / 0/5 | 15.41 [15.35–15.49] |
| lead_53_refined | HIP | 5/5 / 5/5 | 5/5 | n/a | 5/5 / 0/5 | 20.44 [19.73–20.67] |
| lead_6_39_refined | HID | 5/5 / 5/5 | 5/5 | 5/5 | 0/5 / 0/5 | 15.41 [15.14–15.80] |
| lead_53_refined | HID | 5/5 / 5/5 | 5/5 | n/a | 5/5 / 0/5 | 20.21 [19.89–20.41] |
| lead_6_39_refined | HIE | 5/5 / 5/5 | 5/5 | 5/5 | 0/5 / 0/5 | 15.50 [15.36–15.55] |
| lead_53_refined | HIE | 5/5 / 5/5 | 5/5 | n/a | 5/5 / 0/5 | 20.50 [20.16–20.78] |

## Within-lead paired shifts vs HIP baseline

- **lead_6_39_refined, HID − HIP:** docking score Δ median **+0.00 kcal/mol** (range -0.01 to +0.00); MMFF penalty Δ median **+0.00 [-0.20 to +0.44] kcal/mol**.
- **lead_6_39_refined, HIE − HIP:** docking score Δ median **+0.01 kcal/mol** (range +0.00 to +0.01); MMFF penalty Δ median **+0.02 [-0.00 to +0.18] kcal/mol**.
- **lead_53_refined, HID − HIP:** docking score Δ median **-0.11 kcal/mol** (range -0.11 to -0.11); MMFF penalty Δ median **-0.17 [-0.78 to +0.44] kcal/mol**.
- **lead_53_refined, HIE − HIP:** docking score Δ median **-0.10 kcal/mol** (range -0.10 to -0.10); MMFF penalty Δ median **+0.06 [-0.51 to +1.05] kcal/mol**.

## Exceptions

- Zero recovery, overlap, or target-contact exceptions across all rank-1 winners.


## Observed-position polar-H signatures

- `lead_6_39_refined` `[5, 'ligand_donor', 'A276', 'OE1', 'observed_position']`: support {'HIP': 5, 'HID': 5, 'HIE': 5}; persistent ≥4/5 in all states: True.

## Limits

- Controlled protonation sensitivity only; this does **not** predict His335 pKa, binding free energy, or relative potency between 6/39 and 53.
- Separate product-specific MMFF94 references (`34.98 kcal/mol` for 6/39, `88.06 kcal/mol` for 53) are never subtracted across compounds or added to docking scores.
- Frozen pose-derived ligand geometry, dry receptor, and static side chains remain unchanged.

[Case summary](case_summary.csv) · [Paired state deltas](paired_state_comparison.csv) · [Native summary](native_summary.csv) · [His335 atom table](his335_atoms.csv) · [Post-docking strain](post_docking_strain.csv) · [Polar-H geometry](hydrogen_bond_candidates.csv) · [Provenance](experiment.json) · [Pose figures](his335_sensitivity.pdf)

**Next step: review whether both leads remain stable across HIP/HID/HIE and proceed to exporting the reproducible portfolio candidate deliverable joining `celiac.duckdb` provenance with the validated docking, contact, and strain evidence.**
