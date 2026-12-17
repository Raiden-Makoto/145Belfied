# Pose-ranking diagnostic results

The corrected native benchmark passes the existing top-five criterion (4/5), but its total-score first pose recovers native geometry for only 1/5 seeds.

## Executed controls

Compared 11 structures: deposited native adduct plus each seed’s first-ranked and closest sampled poses. Applied the same supplied-pose ADADELTA refinement with mutation/crossover disabled, receptor/anchors fixed, and peptide geometry rigid. All refinements reached the recorded score/movement plateau criteria; this is not a global-minimum guarantee.

Native score changed from -20.24 to -21.80 kcal/mol; the refined native remains 0.585 Å from the deposited pose. Wrong top poses remain near 8.22 Å. Refinement alone does not resolve ranking.

## Measured score preference

Differences below are first-ranked minus closest-sampled pose after refinement. Positive receptor-map differences mean the first-ranked pose has worse receptor interactions under this model. Negative internal differences favor that pose. The total remains favorable because the internal term outweighs the receptor term.

| Seed | First-pose RMSD (Å) | Receptor-map gap | Internal gap | Total gap (kcal/mol) |
| --- | ---: | ---: | ---: | ---: |
| 11 | 1.825 | +0.496 | -1.156 | -0.66 |
| 23 | 8.220 | +3.400 | -4.490 | -1.09 |
| 37 | 8.239 | +3.994 | -5.494 | -1.50 |
| 53 | 8.223 | +3.271 | -3.891 | -0.62 |
| 71 | 2.057 | +0.379 | -1.659 | -1.28 |

The receptor-map calculation follows the engine interpolation formula and excludes the first two tether anchors. The internal term is inferred from the rounded total score minus the map sum; it is not an experimental binding-energy decomposition.

## His335 sensitivity

HIP, HID, and HIE were tested with unchanged selected-pose coordinates. All receptor atoms outside His335 and grid dimensions were verified identical. The largest score change is 0.09 kcal/mol. None reverses the wrong-pose preference in seeds 23, 37, or 53. These fixed-pose controls do not establish pKa or exclude effects on a new docking search.

## Internal-term ablation

Reranked all 250 existing poses using receptor-map energy alone, with the same distinct-pose clustering and threshold. Top-one recovery increases from 1/5 to 3/5; top-five recovery increases from 4/5 to 5/5. This diagnostic removes all internal interactions, including useful penalties, and is not adopted as a screening score.

## Remaining work

Test a covalent-compatible alternative scoring treatment that accounts for ligand conformation without rewarding the wrong folded geometry, and validate it on additional suitable complexes. Also examine the fixed native-versus-generated bond/angle and rigid-fragment geometry. No alternative score has been independently validated here. No generated candidate was docked.

MMFF94s hydrogen-only-optimized internal energies, geometric hydrogen-bond candidates, overlap flags, and all refined poses are saved beside this report. MMFF energies are separate diagnostics and are not added to AD4 scores.

![Score decomposition and ranking recovery](ranking_diagnosis.svg)
