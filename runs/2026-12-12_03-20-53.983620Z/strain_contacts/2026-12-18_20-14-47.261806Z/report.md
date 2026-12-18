# Strain and observed-atom contact audit

**6/39 stereo 01 core 02 is the clearest first geometry-feasibility test**, with an observed-position N5→Gln276 OE1 hydrogen-bond candidate in 5/5 seeds under each receptor. Its MMFF deformation burden remains material. The 53 panels have packing contacts but no geometric N/O hydrogen-bond candidates under the audit criteria; their intrinsic penalties also need refinement. These are pose-refinement priorities; affinity and efficacy remain untested.

Audited **90 existing first-ranked input/seed/receptor poses**: 60 from four receptor-stable panels and 30 from two tip-sensitive input controls. No new docking was run. All pose relaxations converged and preserved chemical identity, true stereochemistry, the amide assignment and fixed atoms. The independent/prepared reference panel contains 31 checked conformers, including 24 fresh-seed ETKDG/MMFF references. Both local relaxation branches also enter the sampled reference pool.

| Stable input family | Sampled-reference penalty median [range], kcal/mol | Three-cap-fixed release median, kcal/mol | Shared observed-position H-bond candidates | Ligand heavy atoms within 4 Å, median |
|---|---:|---:|---|---:|
| candidate_006_site_01_stereo_01 core_02 | 18.6 [18.3–19.3] | 14.3 | atom 5 → A276:OE1 (≥4/5 each receptor) | 58% |
| candidate_053_site_01_stereo_01 core_01 | 25.4 [25.2–25.6] | 18.0 | None | 74% |
| candidate_053_site_01_stereo_01 core_02 | 39.3 [36.9–40.5] | 31.0 | None | 89% |
| candidate_053_site_01_stereo_02 core_01 | 28.2 [27.7–28.5] | 26.9 | None | 83% |

| Stable family | Prepared-input excess over reference, kcal/mol | Docking-added intrinsic energy median, kcal/mol |
|---|---:|---:|
| candidate_006_site_01_stereo_01 core_02 | 6.9 | 11.7 |
| candidate_053_site_01_stereo_01 core_01 | 2.0 | 23.4 |
| candidate_053_site_01_stereo_01 core_02 | 7.1 | 32.2 |
| candidate_053_site_01_stereo_02 core_01 | 2.1 | 26.1 |

The preparation control repeats hydrogen-only optimization on each unchanged input using the same force field. Prepared excess plus docking-added intrinsic energy equals the reference-relative pose penalty. These are conformation-energy differences in the capped model, not separate experimentally measurable binding-energy terms.

All four stable panels have **zero rebuilt-atom or repositioned-observed-atom contacts** among their 60 winners, and zero severe overlaps in the full inspected contact screen including Cys277 backbone. The hydrogen-bond audit uses original docked polar hydrogens, with D–A ≤3.5 Å, H–A ≤2.6 Å and angle ≥120°. Observed-position persistence requires the same ligand/receptor atom signature in at least four of five seeds under every receptor. Packing contacts use a 4 Å heavy-atom cutoff; the coverage fraction is not a solvent-accessible surface calculation. Atom indices are zero-based.

The reference-relative penalties are internal to each capped chemical product and amide-assignment orbit. The 6/39 alternative has about 19 kcal/mol of sampled-reference penalty; the 53 panels have roughly 25–39 kcal/mol. Van der Waals, torsional and angle contributions account for substantial portions; the component table separates them from gas-phase electrostatics. The two 53 stereo 01 inputs support the same broad docking family but differ in frozen geometry and deformation burden. Prefer core 01 over core 02 as the lower-burden packing comparison in this finite audit.

## Energy protocol and limits

Hydrogens are regenerated and minimized with every docked heavy atom fixed. From that same starting geometry, two independent MMFF94 relaxations keep either Cys CA/CB or CA/CB/SG fixed. All amides remain in their original discrete assignment with ±5° planar windows. MMFF94 uses constant dielectric 1; a fresh unconstrained force field evaluates each final geometry so restraint penalties are excluded. Bond, angle, stretch-bend, out-of-plane, torsion, van der Waals and electrostatic terms sum to each pose energy. Component medians need not sum to the overall median. [RDKit force-field API](https://www.rdkit.org/docs/source/rdkit.ForceField.rdForceField.html).

The sampled reference is the lowest energy found among prepared and independently embedded same-orbit conformers plus both successful pose-relaxation branches. It is a finite-pool reference, not a proven global minimum. Unfound lower minima would increase the reference-relative penalty. Local release penalties measure relaxation from the starting pose, and the reference penalty also includes the excess of its reached local basin.

The three-cap-fixed branch reaches a lower local energy than the two-anchor branch in **25/90** cases by more than 0.05 kcal/mol. That reflects different local basins; the two-anchor optimizations are not global minima. Their difference cannot be interpreted as an isolated cysteine-cap energy. Both branches are retained as sensitivity diagnostics and feasible sampled-reference candidates.

These are vacuum capped-adduct deformation diagnostics, with the same artificial cysteine cap in every comparison. Protein stabilization, solvent and entropy are absent. A high penalty can be compensated by an actual binding environment; no universal pass/fail threshold is applied here. MMFF energies are not added to docking scores, used as populations or converted to affinity. Contacts are measured on original docked coordinates and actual docked polar hydrogens, independently of the hydrogen-relaxed or vacuum-relaxed geometries. None of the relaxed structures has been redocked or shown to retain the binding pose.

## Follow-up priority

Use 6/39 stereo 01 core 02 for the first restrained geometry-feasibility test: assess whether its deformation burden can fall while the observed Gln276 contact and covalent geometry remain compatible with the pocket. Keep 53 stereo 01 core 01 as the bulkier packing comparison. Hold 53 stereo 02 core 01 and the higher-burden 53 stereo 01 core 02 for refinement rather than promoting their raw scores. This prioritizes pose checks, not compounds by potency.

[Family metrics and energy terms](family_summary.csv) · [Per-receptor summary](receptor_summary.csv) · [Original-pose atom contacts](atom_contacts.csv) · [Original-pose H-bond candidates](hydrogen_bond_candidates.csv) · [All sampled reference candidates](all_reference_candidates.csv) · [Prepared-input controls](prepared_input_controls.csv) · [All pose calculations](pose_audit.csv) · [Figures](strain_contact_audit.pdf) · [Provenance](audit.json)

**Next step: run a restrained geometry-feasibility check on 6/39 stereo 01 core 02 to test whether strain can decrease while its observed Gln276 contact survives.**
