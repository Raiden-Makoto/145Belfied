# Recovery investigation and selected reference

**Selected reference: 9BC2, the published TG2 Michael adduct.** Its class-matched native benchmark passes 5/5 seeds, including first-ranked recovery in every seed. The original AutoDock-GPU score and search limits were used; the 2 Å/top-five/4-of-5 gate was unchanged.

## Why the reference changed

The 54 generated candidates contain 38 acrylamide-like motifs and 39 carbonyl-Michael motif matches, with zero DON-like motifs. Structural motifs do not establish reactivity or TG2 activity. DON-specific restraints cannot be assumed to transfer to this batch.

9BC2 contains the matching Michael thioether product and was tested without DON-specific restraints or reference-fitted starting poses. This is evidence for a useful class-matched benchmark, not proof that warhead class alone explains the failures on other complexes.

| Seed | First-ranked RMSD (Å) | Best top-five RMSD (Å) | Pass |
| --- | ---: | ---: | --- |
| 11 | 1.34920 | 1.34920 | Yes |
| 23 | 1.34725 | 1.34725 | Yes |
| 37 | 1.33921 | 1.33921 | Yes |
| 53 | 1.34886 | 1.34886 | Yes |
| 71 | 1.34332 | 1.34332 | Yes |

The 250 searches started from an independently embedded conformer approximately 11.25 Å from the native ligand. RMSD includes the 50 inhibitor heavy atoms in the receptor frame, excludes the three added cysteine atoms, and never superposes the predicted ligand. Six deposited product stereocenters, fixed amides, anchors, and the covalent bond are checked. Exact reanalysis reproduces all pose/seed metrics.

## What the additional controls showed

Frozen input geometry can approach the native pose (0.52 Å for 2Q3Z; 0.40 Å for 3S3J). Local refinement converged while remaining within 0.85 Å, so geometric reachability alone does not explain the misses. Reference-informed fits were diagnostic controls and never seeded blind searches.

| Experimental method | Target | Top-one recovery | Top-five recovery |
| --- | --- | ---: | ---: |
| Full MMFF + receptor maps | 2Q3Z | 0/5 | 0/5 |
| Full MMFF + receptor maps | 3S3J | 0/5 | 0/5 |
| Soft DON contact restraints | 2Q3Z | 0/5 | 0/5 |
| Soft DON contact restraints | 3S3J | 0/5 | 0/5 |
| Staged DON heads + GPU peptide sampling | 2Q3Z | 5/5 | 5/5 |
| Staged DON heads + GPU peptide sampling | 3S3J | 0/5 | 1/5 |

The staged DON trial improves 2Q3Z but still fails 3S3J. An earlier staged attempt used incorrect CLI bond indices and is marked invalid-preparation; it is excluded from the table. Mandatory input checks now verify all intended fixed bonds and rigid amides before docking. One out-of-grid 3S3J pose is retained as invalid rather than aborting the remaining analysis. Compute budgets and priors differ between these development trials; the table is not a controlled comparison of scoring functions.

## Model limits and next use

The 9BC2 receptor required 52 missing sidechain atoms across 16 residues, including Arg317 near the pocket. Observed coordinates were retained during repair. Donors were residue-identity matched: 2Q3Z for most repairs and 3S3J for Val224, avoiding the Gly224 sequence conflict in 2Q3Z. Unresolved whole residues were not built. His335 is HIP (one missing H added by the template); Cys370/Cys371 remain CYX/CYX. Water/sulfate omission and protonation remain initial assumptions.

The five-character component identifier A1ALE is preserved from mmCIF; a legacy three-character PDB conversion is not used as ligand chemistry. The native saturated product, including its new adduct stereocenter, is modeled rather than the unreacted alkene.

Use this as a native pose-recovery gate for the Michael-carbonyl branch. Review candidate electrophile sites, product chemistry, and any new stereocenters before candidate docking. The 15 structures without that motif need separate binding-mode/reactivity assessment. No candidate was docked or excluded by this investigation. This single known complex does not validate general affinity ranking or drug efficacy.

Shared defaults now select 9BC2 in `runs/redocking.toml` and `tools/docking/active_reference.json`. The standard preparation entry point follows that selection; `--target 2Q3Z` retains the historical DON workflow.

![Native recovery](native_recovery.svg)
