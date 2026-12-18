# Representative-pose inspection and proposed follow-up

**Recommended set: candidate groups 6/39 and 12 as the primary follow-up, plus 53 as a bulkier comparison. Retain both adduct stereoisomers in every group: six unique products / eight provenance-linked variant records.** Candidate 39 shares the same products as 6. No follow-up docking was launched by this inspection.

This is a compact computational follow-up set chosen from contact evidence, reproducibility and model sensitivity. It is not an affinity ranking, a list of confirmed inhibitors, or proof that a carbonyl-Michael motif will react with TG2.

## Selected groups

| Group | Unique products | Role | Evidence / limit |
| --- | ---: | --- | --- |
| 6/39 | 2 | Primary | Both stereoisomers: five-seed Trp241/Cys277 geometric donor contacts; no direct rebuilt-atom contacts in inspected poses. Duplicate provenance retained. |
| 12 | 2 | Primary | Five-seed recurring poses; Gln276 OE1 or Asn333 ND2 contact candidates. No direct rebuilt-atom contacts. CF3 substitution and parent MW 481.6 remain context. |
| 53 | 2 | Bulkier comparison | Five-seed recurring poses, no direct rebuilt-atom contacts; stereo 02 has Asn333 backbone-N donor geometry. Stereo 01 lacks a persistent detected N/O H-bond. Parent MW 542.5 and a more exposed pose make this a comparison, not a presumed superior lead. |

No stereoisomer is dropped based on a score difference. No molecular-weight cutoff excludes a compound; the 53 comparison tests a different pose/contact pattern. Lack of a detected protein H-bond is not evidence of inactivity.

## What atom-level review changed

- The earlier 13/19 repaired-residue proximity flags reduce to **11/19 best poses with direct contacts to rebuilt atoms** at 4 Å. Candidate 12 stereo 02 contacts observed atoms of Arg317; candidate 41 contacts observed atoms of Glu329. Neither flag justifies claiming direct contact to a rebuilt atom.
- All direct rebuilt-atom contacts in the best poses involve **Glu329 CD and/or OE2**. These are proximity observations, not evidence that rebuilding caused the pose or improved its score. None meets the defined hydrogen-bond geometry to a rebuilt receptor atom.
- The prepared receptor has 52 template-repaired heavy atoms and 63 other atom-name/coordinate differences from deposited positions. The latter can include preparation flips and symmetry-related atom renaming; they are not 63 newly built atoms. Contacts to those modified/name-different observed positions occur in 0/101 inspected poses at the chosen cutoff.
- Candidate 29 has a persistent His335 ND1 donor contact in the current HIP model. Observed heavy-atom coordinates do not verify the protonation assignment. It is a useful receptor/protonation-sensitivity control, not a clean reason to prefer its favorable score.
- Candidates 32/44 give a useful matched stereochemical pair: both reproduce Trp241/Cys277 geometry, but both sit near rebuilt Glu329. Their docking-score difference is not measured stereoselectivity.

## Competing families: 30, 48 and 55

| Candidate | Lowest-score family: top 1 / top 5 seeds | Alternative family: top 1 / top 5 | Representative RMSD | Alternative minus best score |
| --- | --- | --- | ---: | ---: |
| 30 | 1/5 / 1/5 | 3/5 / 5/5 | 9.66 Å | 0.28 kcal/mol |
| 48 | 1/5 / 2/5 | 2/5 / 5/5 | 8.65 Å | 1.92 kcal/mol |
| 55 | 3/5 / 3/5 | 2/5 / 5/5 | 11.98 Å | 1.64 kcal/mol |

The alternative shown is cluster 2 for 30/55 and cluster 4 for 48. Those alternatives recur among the top five in all seeds and have no direct Glu329 rebuilt-atom contact in their representatives. All clusters, including other competing families, are retained in `cluster_inspection.csv` and the view bundle.

- **30:** the low-score, Glu329-adjacent family uses a His335 donor contact; the recurrent extended family instead shows Trp241/Cys277 donor geometry. This is a distinct binding-mode hypothesis, not merely duplicate poses.
- **48:** the Glu329-adjacent lowest-score family competes with several extended families. Its intermittent recovery and lack of a persistent top-one directional contact prevent a clear pose choice.
- **55:** the low-score family has hydroxyl-to-Ser328-backbone geometry; the extended alternative has Gln276 and Ile331-backbone contact candidates. Different pocket placements and interaction patterns remain unresolved.

Do not discard these compounds as inactive. They need sampling and receptor-model sensitivity work before their best scores support a follow-up choice.

## Complete product recommendations

| Product | Candidate aliases | Role | Top-one seeds in best cluster | Direct rebuilt-atom-contact seeds |
| --- | --- | --- | ---: | ---: |
| candidate_006_site_01_stereo_01 | 6/39 | primary_followup | 5/5 | 0/5 |
| candidate_006_site_01_stereo_02 | 6/39 | primary_followup | 5/5 | 0/5 |
| candidate_012_site_01_stereo_01 | 12 | primary_followup | 5/5 | 0/5 |
| candidate_012_site_01_stereo_02 | 12 | primary_followup | 5/5 | 0/5 |
| candidate_015_site_01_stereo_01 | 15 | reserve_consistent | 5/5 | 5/5 |
| candidate_021_site_01_stereo_01 | 21 | reserve_consistent | 4/5 | 4/5 |
| candidate_028_site_01_stereo_01 | 28 | reserve_consistent | 5/5 | 5/5 |
| candidate_029_site_01_stereo_01 | 29 | receptor_sensitivity_control | 5/5 | 5/5 |
| candidate_030_site_01_stereo_01 | 30 | resolve_competing_modes | 1/5 | 1/5 |
| candidate_032_site_01_stereo_01 | 32 | receptor_sensitivity_control | 5/5 | 5/5 |
| candidate_041_site_01_stereo_01 | 41 | reserve_consistent | 5/5 | 0/5 |
| candidate_042_site_01_stereo_01 | 42 | reserve_consistent | 5/5 | 0/5 |
| candidate_044_site_01_stereo_01 | 44 | receptor_sensitivity_control | 5/5 | 5/5 |
| candidate_048_site_01_stereo_01 | 48 | resolve_competing_modes | 1/5 | 3/5 |
| candidate_052_site_01_stereo_01 | 52 | reserve_consistent | 5/5 | 5/5 |
| candidate_052_site_01_stereo_02 | 52 | reserve_consistent | 5/5 | 5/5 |
| candidate_053_site_01_stereo_01 | 53 | comparison_followup | 5/5 | 0/5 |
| candidate_053_site_01_stereo_02 | 53 | comparison_followup | 5/5 | 0/5 |
| candidate_055_site_01_stereo_01 | 55 | resolve_competing_modes | 3/5 | 3/5 |

## Views and reproducibility

The inspection covers **101 saved poses**, including all 95 seed winners and **28 cluster representatives**. All 12 competing cluster representatives for 30/48/55 are included. [Three-view molecular inspection PDF](pose_inspection.pdf) and per-representative PNGs/SDFs retain the fixed receptor frame.

`contacts.csv` records specific receptor atom identities and atom origins. `hydrogen_bond_candidates.csv` records donor–acceptor and H–acceptor distances plus angles. `product_inspection.csv` records seed persistence and the fraction of parent heavy atoms within 4 Å of protein; that fraction is neither SASA nor a burial/free-energy calculation.

Geometric H-bond candidates use D–A ≤3.5 Å, H–A ≤2.6 Å and D–H–A ≥120°, actual docked polar H coordinates, and the prepared receptor hydrogens. Only N/O donor/acceptor sites are classified; sulfur/halogen and water-mediated interactions are not exhaustively typed. The ligand cysteine cap is excluded; observed Cys277 backbone atoms are included. [Rule-based interaction background](https://github.com/pharmai/plip/blob/master/DOCUMENTATION.md), [RDKit feature definitions](https://github.com/rdkit/rdkit/blob/master/Data/BaseFeatures.fdef).

These contacts depend on prepared hydrogen positions and the rigid receptor. No pKa, thermodynamic occupancy, complete conformational strain, receptor ensemble, solvent free energy or binding potency is inferred. Direct-contact avoidance lowers one source of model sensitivity; it does not make any pose independent of receptor preparation.

The next computational follow-up is higher-budget, independent-seed sampling of the six shortlisted products with preparation-sensitivity checks. Any changed receptor/protonation model needs its native-reference control assessed before score comparisons. This inspection does not launch that follow-up.
