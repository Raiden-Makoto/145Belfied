# Chemistry review before candidate docking

**No candidate docking is authorized or performed by this review. Original inputs are unchanged.**

| Recommendation | Candidates | Prepared variants |
| --- | ---: | ---: |
| consider_for_pilot | 16 | 21 |
| defer_pending_preparation | 23 | 11 |
| separate_method_review | 15 | 0 |

**Candidates reasonable to consider for a first pilot:** 6, 12, 15, 21, 28, 29, 30, 32, 39, 41, 42, 44, 48, 52, 53, 55.

These have one amide-Michael site, no detected unresolved non-cage parent stereo, no identified strong acid/free aliphatic base requiring a different microstate, and no flagged technical defect or frozen cis-like secondary amide. This is a computational chemistry recommendation, not proof of reactivity or a drug-quality classification. Substituted acceptors retain every prepared stereoisomer. All existing alerts remain attached.

## Findings that change the initial preparation assessment

- **1:** the acylurea region contains a secondary amide frozen near 4 degrees. Planarity alone passed preparation, but a cis-like rotamer needs a supported alternative before comparison; it is not declared chemically impossible.
- **8:** Meeko opened the seven-membered diazepane with CG0/G0 closure pseudoatoms. AutoDock-GPU v1.6 supports those types (CG0 uses C; G0 needs no map), so absent literal CG0/G0 map files are not a defect. Defer from the simple pilot until ring-closure evaluation is added; that branch was not exercised by 9BC2 native recovery.
- **5, 20, 26:** free aliphatic amines require a pH-dependent neutral/protonated-state assessment. Do not assume the neutral supplied SMILES is the only relevant state.
- **20:** modern stereo perception additionally finds unresolved relative stereochemistry on the disubstituted cyclohexane. The earlier legacy-center check missed this.
- **45:** the acidic tetrazole requires tetrazolate/tautomer assessment. Both newly generated adduct stereoisomers remain separate.
- **27:** N–CH2–O functionality merits stability review. **50:** the actual structure contains an acylhydrazide N–N bond; its catalog label `Oxygen-nitrogen_single_bond` is not a literal description of the matched atoms. Both need chemistry assessment.
- **43:** the beta carbon is directly attached to pyrrolic nitrogen; the activated-alkene electronics are not a plain alkyl-substituted acrylamide. Defer rather than treating the motif match alone as transfer validation.
- Existing holds remain for unspecified parent stereo, candidate 9’s competing sites, and candidate 24’s non-amide/beta-dicarbonyl chemistry. Candidate 40 also has a free thiol; candidate 25 has a hemiaminal.

## All candidate decisions

| Candidate | Recommendation | Prepared variants | Reason / caution |
| --- | --- | ---: | --- |
| 1 | defer_pending_preparation | 1 | Frozen cis-like secondary amide; prepare and compare supported rotamers |
| 2 | separate_method_review | 0 | No carbonyl-Michael site; do not force this attachment |
| 3 | separate_method_review | 0 | No carbonyl-Michael site; do not force this attachment |
| 4 | defer_pending_preparation | 0 | Unspecified parent stereochemistry; Additional unresolved dependent ring stereochemistry; Existing product hold remains; High parent flexibility; context flag, not exclusion |
| 5 | defer_pending_preparation | 1 | Evaluate neutral/protonated amine microstates at the selected pH |
| 6 | consider_for_pilot | 2 | No additional blocker identified; Substituted acceptor; retain all enumerated product stereoisomers |
| 7 | defer_pending_preparation | 0 | Unspecified parent stereochemistry; Existing product hold remains |
| 8 | defer_pending_preparation | 1 | Flexible-ring closure is outside the native benchmark; add explicit closure validation |
| 9 | defer_pending_preparation | 0 | Multiple electrophile sites; choose or explicitly compare mono-adduct routes; Existing product hold remains; Evaluate carboxylate state at the selected pH; Substituted acceptor; retain all enumerated product stereoisomers |
| 10 | separate_method_review | 0 | No carbonyl-Michael site; do not force this attachment; High parent flexibility; context flag, not exclusion |
| 11 | separate_method_review | 0 | No carbonyl-Michael site; do not force this attachment |
| 12 | consider_for_pilot | 2 | No additional blocker identified; Substituted acceptor; retain all enumerated product stereoisomers |
| 13 | defer_pending_preparation | 0 | Unspecified parent stereochemistry; Existing product hold remains |
| 14 | separate_method_review | 0 | No carbonyl-Michael site; do not force this attachment |
| 15 | consider_for_pilot | 1 | No additional blocker identified |
| 16 | separate_method_review | 0 | No carbonyl-Michael site; do not force this attachment; High parent flexibility; context flag, not exclusion |
| 17 | separate_method_review | 0 | No carbonyl-Michael site; do not force this attachment |
| 18 | defer_pending_preparation | 0 | Unspecified parent stereochemistry; Existing product hold remains |
| 19 | defer_pending_preparation | 0 | Unspecified parent stereochemistry; Existing product hold remains |
| 20 | defer_pending_preparation | 1 | Additional unresolved dependent ring stereochemistry; Evaluate neutral/protonated amine microstates at the selected pH |
| 21 | consider_for_pilot | 1 | No additional blocker identified |
| 22 | separate_method_review | 0 | No carbonyl-Michael site; do not force this attachment; High parent flexibility; context flag, not exclusion |
| 23 | defer_pending_preparation | 0 | Unspecified parent stereochemistry; Additional unresolved dependent ring stereochemistry; Existing product hold remains |
| 24 | defer_pending_preparation | 0 | Existing product hold remains |
| 25 | defer_pending_preparation | 0 | Unspecified parent stereochemistry; Existing product hold remains; Evaluate neutral/protonated amine microstates at the selected pH; N,O-acetal/hemiaminal stability requires chemistry review |
| 26 | defer_pending_preparation | 1 | Evaluate neutral/protonated amine microstates at the selected pH |
| 27 | defer_pending_preparation | 1 | N,O-acetal/hemiaminal stability requires chemistry review |
| 28 | consider_for_pilot | 1 | No additional blocker identified |
| 29 | consider_for_pilot | 1 | No additional blocker identified |
| 30 | consider_for_pilot | 1 | No additional blocker identified |
| 31 | separate_method_review | 0 | No carbonyl-Michael site; do not force this attachment |
| 32 | consider_for_pilot | 1 | No additional blocker identified |
| 33 | separate_method_review | 0 | No carbonyl-Michael site; do not force this attachment |
| 34 | defer_pending_preparation | 0 | Unspecified parent stereochemistry; Existing product hold remains |
| 35 | defer_pending_preparation | 0 | Unspecified parent stereochemistry; Additional unresolved dependent ring stereochemistry; Existing product hold remains |
| 36 | defer_pending_preparation | 0 | Unspecified parent stereochemistry; Additional unresolved dependent ring stereochemistry; Existing product hold remains |
| 38 | separate_method_review | 0 | No carbonyl-Michael site; do not force this attachment |
| 39 | consider_for_pilot | 2 | No additional blocker identified; Substituted acceptor; retain all enumerated product stereoisomers |
| 40 | defer_pending_preparation | 0 | Unspecified parent stereochemistry; Existing product hold remains; Additional thiol reactivity/intramolecular reaction needs review |
| 41 | consider_for_pilot | 1 | No additional blocker identified |
| 42 | consider_for_pilot | 1 | No additional blocker identified |
| 43 | defer_pending_preparation | 2 | Beta heteroatom substitution changes the reference-warhead electronics; Parent MW >500; context flag, not exclusion; High parent flexibility; context flag, not exclusion; Substituted acceptor; retain all enumerated product stereoisomers |
| 44 | consider_for_pilot | 1 | No additional blocker identified |
| 45 | defer_pending_preparation | 2 | Evaluate tetrazolate/prototropic states; neutral-only input is insufficient; Substituted acceptor; retain all enumerated product stereoisomers |
| 46 | defer_pending_preparation | 0 | Unspecified parent stereochemistry; Existing product hold remains |
| 47 | separate_method_review | 0 | No carbonyl-Michael site; do not force this attachment |
| 48 | consider_for_pilot | 1 | No additional blocker identified |
| 49 | separate_method_review | 0 | No carbonyl-Michael site; do not force this attachment |
| 50 | defer_pending_preparation | 1 | Hydrazide N-N chemistry and protonation need separate assessment |
| 51 | separate_method_review | 0 | No carbonyl-Michael site; do not force this attachment |
| 52 | consider_for_pilot | 2 | No additional blocker identified; Substituted acceptor; retain all enumerated product stereoisomers |
| 53 | consider_for_pilot | 2 | No additional blocker identified; Parent MW >500; context flag, not exclusion; Substituted acceptor; retain all enumerated product stereoisomers |
| 54 | separate_method_review | 0 | No carbonyl-Michael site; do not force this attachment |
| 55 | consider_for_pilot | 1 | No additional blocker identified |

## Evidence and limits

Every saved source/output hash was verified before review. The audit independently checks product atom/bond/hydrogen balance, the intended sulfur link, 3D stereochemistry, Meeko graph reconstruction, fixed amides, protein-anchor coordinates, sulfur bond length, severe intraligand overlap, and grid atom-type coverage. Variant-level details are in `variant_review.csv` and `summary.json`. Initial conformer contacts with the receptor are not used as a fit gate: those coordinates are undocked starts.

A Michael-acceptor catalog alert is expected for the intended electrophile. No PAINS/Brenk alert is treated here as a potency measurement or an automatic exclusion. Long chains, parent mass, and flexibility are context flags; no oral-drug cutoff or NLL-based potency ranking is imposed.

Modern stereo perception reports dependent bridgehead sites in the standard adamantane cage as well as genuine additional relative ring stereo. The known rigid adamantane topology is recorded separately; those cage descriptors are not blindly enumerated as independent stereoisomers. No ambiguity outside that exact cage is waived.

Protonation assessment is qualitative. No candidate-specific pKa, assay pH, reaction rate, stability measurement, or microstate population is claimed. The pilot list still uses one frozen amide/conformer model per stereoisomer; later comparisons should account for preparation sensitivity. A known native-reference recovery result does not establish candidate affinity.

## Structure sheets

Parent structures with candidate IDs and review routes: [1–18](parent_structures_1.svg), [19–36](parent_structures_2.svg), [37–54](parent_structures_3.svg). These sheet ranges are record positions; candidate IDs retain their original numbering.

## Sources

- [reaction](https://pmc.ncbi.nlm.nih.gov/articles/PMC5308545/)
- [tetrazole](https://pmc.ncbi.nlm.nih.gov/articles/PMC3640829/)
- [piperazine](https://pubs.rsc.org/en/content/articlehtml/2022/ra/d2ra03761k)
- [stereo](https://www.rdkit.org/docs/RDKit_Book.html#identification-of-potential-stereoatoms-stereobonds)
- [alerts](https://github.com/rdkit/rdkit/blob/master/Code/GraphMol/FilterCatalog/README)
- [amide](https://www.sciencedirect.com/science/article/abs/pii/S0040403918306361)
- [gpu_atom_types](https://raw.githubusercontent.com/forlilab/AutoDock-GPU/v1.6/host/src/processligand.cpp)
