# TG2Scout

Model-driven discovery of TG2 inhibitors for celiac disease.

## Project brief

Build a model-driven drug discovery workflow for celiac disease. The long-term
goal is a treatment that restores lasting immune tolerance to gluten after
treatment ends. The first project is narrower. Give a model a human protein
target and a set of reference compounds, then have it propose molecules that
could block a disease-relevant effect of that target.

**The model decides the structure of the new molecule.** We provide the
target, reference structures, and criteria for ranking candidates. The model
chooses the chemical changes.

## First target

| Item | First project |
| --- | --- |
| **X — target protein** | Human transglutaminase 2 (TG2, encoded by `TGM2`). |
| **Y — effect to block** | TG2 deamidates certain gluten peptides, which helps them trigger a celiac immune response. The desired activity is inhibition of TG2-mediated gluten deamidation. |
| **A–F — seed compounds** | Six distinct molecules with measured inhibition of human TG2 from the same published assay series. These are reference structures for generation. The wider data can include compounds measured against related proteins. |
| **G — generated candidate** | A model-generated molecular structure, traceable to its reference compound and ranked using target-based screening. |

[TG2 inhibition study in celiac disease](https://www.nature.com/articles/s41590-024-01867-0)

## Data and model

| Component | Use | Source |
| --- | --- | --- |
| Reference compounds | Start with six of the 17 assay hits in one BindingDB study. Retain each compound's SMILES, measured inhibition constant, assay, and source. For expansion, query human TG2 by UniProt ID `P21980`. | [Study data](https://bindingdb.org/rwd/jsp/dbsearch/PrimarySearch_ki.jsp?entryid=50023280&tag=entry) · [BindingDB API](https://www.bindingdb.org/rwd/bind/BindingDBRESTfulAPI.jsp) |
| Target structure | Use human TG2 Michael-adduct complex `9BC2` for the carbonyl-Michael candidate branch. Retain `2Q3Z`/`3S3J` as DON controls and `3S3P` for comparison. | [RCSB PDB 9BC2](https://www.rcsb.org/structure/9BC2) · [Primary study](https://doi.org/10.1073/pnas.2407066121) |
| Generator | Use **REINVENT4 Mol2Mol**, with the pretrained PubChem checkpoint `pubchem_ecfp4_with_count_with_rank_reinvent4_dict_voc.prior`. **The first version requires no training or fine-tuning.** | [REINVENT4](https://github.com/MolecularAI/REINVENT4) · [Weights](https://zenodo.org/records/20701824) · [Sampling docs](https://github.com/MolecularAI/REINVENT4/blob/main/contrib/reinvent-doc/tutorials/sampling.md) |

## How the parts fit together

1. **SQL prepares the data.** Store compounds and assay measurements, select
   seeds from comparable assays, and export their structures. Keep different
   measurement types such as `Ki` and `IC50` distinct.
2. **R runs the workflow.** Read the SQL export, prepare the seed input, call
   REINVENT4, and import its outputs. R also summarizes the generated and
   screened candidates.
3. **Mol2Mol generates the molecules.** The first run samples analogues from
   each reference separately. It uses the reference molecule as its input. The
   TG2 structure enters at screening, so this setup does not jointly condition
   generation on all six references and the protein pocket.
4. **Target-based screening ranks the candidates.** Deduplicate structures and
   check plausible poses against TG2. For covalent candidates, use a compatible
   covalent docking method and first check the setup against the observed pose
   of the co-crystallized ligand. Store the model's generation score and
   docking results in separate columns, linked to the generated molecule and
   its parent in SQL. [Tethered docking documentation](https://meeko.readthedocs.io/en/develop/tutorial3.html)

## Scope and deliverable

Keep the computational project free and small enough to run on a Mac. Use
**R and SQL** for the data and workflow around the pretrained generator.
The first portfolio deliverable is a reproducible run that exports a short
list of model-generated structures, their parent compounds, and the evidence
used to rank them.

Docking provides a hypothesis about binding geometry. Laboratory assays would
be needed to measure whether a candidate blocks gluten deamidation. Lasting
gluten tolerance after treatment ends is a separate outcome. The first project
only addresses candidate design for TG2 inhibition.

## Script organization

Run commands from the project root. Scripts are grouped by workflow phase:

```text
scripts/
  common/
    paths.r                  # Portable paths for reports and database provenance
    path_privacy.py          # Redact local user directories from tool output
  data/
    preview.r                # Inspect imported study measurements
    clean_data.r             # Check duplicate identifiers and structures
  seeds/
    select_seed.r            # Select six reference compounds
    prepare_inputs.r         # Save the selection and update sampling paths
  generation/
    prepare_sampling.r       # Point the shared TOML at a saved run
    reinvent.sh              # Launch Mol2Mol with Conda
    run_reinvent.py           # Redact REINVENT console and log output
    import_generated.r       # Import outputs into DuckDB
    view_candidates.r        # Browse imported candidates
  screening/
    filter_candidates.r      # Filter and export screening candidates
    candidate_properties.py  # RDKit helper used by the R filter
  target/
    prepare_target.r         # Inspect TG2 and extract bound-state coordinates
    compare_targets.r        # Compare TG2 pocket coverage and align references
```

SQL import scripts remain in `sql/`, and saved run inputs and outputs remain in
`runs/`. Structure inspection and preparation scripts live in `scripts/target/`.
Saved reports, CSV provenance, and database source paths use project-relative
paths. External local paths are hidden; the REINVENT launcher also redacts user
directories in console messages, log files, and tracebacks.

## Load the study data

From the VS Code terminal in the project root, run:

```sh
duckdb -bail celiac.duckdb < sql/fetch.sql
```

The script reads the study's ChEMBL activity export over HTTPS and refreshes
`tg2_measurements`. The verified import contains 17 human TG2 measurements
from assay `CHEMBL6115455`, all reported as Ki in nM.
[ChEMBL activity export](https://www.ebi.ac.uk/chembl/api/data/activity.json?document_chembl_id=CHEMBL6114950&target_chembl_id=CHEMBL2730&standard_type=Ki&limit=100)

To browse the table or run queries in a browser, start the local UI with
`duckdb -ui celiac.duckdb`. [DuckDB UI documentation](https://duckdb.org/docs/stable/core_extensions/ui)

## Generator libraries

The supporting Python libraries use a separate Conda environment:

```sh
conda env create -f environment.yml
conda activate celiac-reinvent
```

`environment.yml` targets the libraries listed by REINVENT4 v4.9. Conda installs
the Apple Silicon builds of PyTorch, RDKit, and the other available dependencies;
pip inside that environment installs `apted` and `mmpdb`, whose required versions
are unavailable on conda-forge for this platform. Conda's PyTorch package requires
`setuptools <82`, which differs from upstream REINVENT4's `setuptools >=83`
requirement. The launcher below runs the source directly with Conda's libraries,
so pip does not replace those packages. SciPy is included because REINVENT4
imports it at startup even though it is absent from the upstream dependency list.

REINVENT4 v4.9 source is downloaded to `tools/REINVENT4/`, pinned to commit
`0f075b349ed22015e0406350c6f426701bb0815d`. Large optional examples in `contrib/`
are omitted. The Mol2Mol checkpoint is in `models/`. Source revision, download
URLs, and checksums are recorded in `tools/REINVENT4.source.txt` and
`models/mol2mol.source.txt`; the downloaded source and weights are ignored by Git.

Check the CLI from the project root with:

```sh
bash scripts/generation/reinvent.sh --help
```

The launcher selects `celiac-reinvent` automatically. Sampling settings live in
one shared file, `runs/sampling.toml`. `prepare_inputs.r` updates its `smiles_file`
and `output_file` paths automatically using the new run folder's timestamp.
To point it at an existing run instead:

```sh
Rscript scripts/generation/prepare_sampling.r runs/2026-12-12_03-20-53.983620Z
```

Then run generation with:

```sh
bash scripts/generation/reinvent.sh runs/sampling.toml
```

The first MPS batch completed: 60 attempts produced 55 valid, distinct structures;
five invalid outputs were removed. All output parent structures resolve to the
six selected seeds, and all NLL values are finite. One generated structure is
identical to a seed, so it should be excluded when selecting new candidates.
Results and the log are in `runs/2026-12-12_03-20-53.983620Z/generated.csv` and
`sampling.log` in the same folder. REINVENT4 automatically disabled input SMILES
randomization for this transformer model. Re-running generation for the same
folder overwrites that folder's `generated.csv`.

## Current status

The class-matched **9BC2 Michael-adduct benchmark passes 5/5 seeds**, including
first-ranked recovery at 1.34–1.35 Å. Shared preparation/redocking defaults now
select 9BC2. Candidate motif review finds 39 carbonyl-Michael matches (38
acrylamide-like) and no DON-like structures. The reviewed exploratory pilot has
docked 16 candidates represented by 21 variants / 19 unique adduct products;
the other 38 candidates remain deferred or on a separate-method route.
The six-product shortlist follow-up has completed 3,000 additional searches.
It exposes preparation, ranking, and sampling sensitivity; candidate 12's first
adduct shows the closest agreement across preparations, with a cutoff-sensitive
relationship to the pilot. The results do not support selecting compounds by
raw docking score. A checked ensemble now contains 32 new conformations and
12 historical controls across the six products. Its balanced 3,250-search
candidate/native comparison is complete: the fresh native control passes 5/5
and all 3,000 candidate poses pass chemistry/geometry QC and the severe-overlap
screen. Only candidate 53 stereo 01 retains the shared leading family across
both new geometry panels; the other five remain geometry/sampling sensitive.
A subsequent 2,550-search Glu329 tip comparison retains native recovery 5/5
under all three receptors. Both flagged original candidate families disappear
from the tested alternate-tip searches, while matched alternative-input
families remain reproducible. Candidate 53 stereo 01 retains its original
family across all receptors. The subsequent restrained test lowers 6/39 stereo 01 core 02’s median
capped-adduct penalty from 18.6 to 9.9 kcal/mol while retaining its geometric
Gln276 contact in all 15 primary endpoints. This is bounded local feasibility;
fresh-seed redocking of the checked refined/control pair is complete. Native controls
recover 5/5 under all three receptors. Refined-input family/contact recovery
is first-ranked in 5/5, 5/5 and 4/5 seeds, and top-five family recovery is 5/5
throughout. Its post-docking median penalty is about 15.4–15.5 versus 18.0
kcal/mol for the matched control; the original 9.9 kcal/mol refined penalty
does not survive fully. One competing winner contacts repaired Glu329 atoms.
Fresh-seed redocking of 53 stereo 01 core 01's refined/control pair is now
complete at the same 2,250-search budget: native controls recover 5/5 under all
three receptors, all 1,500 candidate poses pass chemistry/geometry and
severe-overlap QC, and clean first-ranked family recovery is 5/5 across every
receptor, input, and frozen reference (target, unrefined control, core-01, and
shared pooled). No competing-winner exceptions, rebuilt-atom contacts, or
observed-position H-bonds occur across the 30 winners. Median post-docking
MMFF penalty is 20.2 kcal/mol for the refined input versus 25.4 kcal/mol for
the matched control (paired delta −5.19 kcal/mol, range −5.61 to −4.50;
rebounded from the prepared refined 16.22 kcal/mol). Subsequent 9BC2 His335
`HIP`/`HID`/`HIE` protonation sensitivity (2,250 searches) passes 5/5 native
and 5/5 clean top-1 recovery for both validated leads under all three states
with zero exceptions, preserving 6/39's Gln276 H-bond (5/5 each) and showing
≤0.11 kcal/mol median docking-score shifts. See [the recovery investigation](tools/docking/recovery_review/report.md) for
results, rejected experiments, and model limitations.

The DuckDB import and R seed selection are working. From the project root, run:

```sh
Rscript scripts/seeds/prepare_inputs.r
```

This selects six compounds and saves them under `runs/<UTC timestamp>/`.
In an existing R session, `source("scripts/seeds/prepare_inputs.r")` reuses
`selected_seeds` and `selection_seed` if both are present; otherwise it runs
the selector first. Source `scripts/seeds/select_seed.r` again to choose a fresh set.

Each run contains:

- `seeds.csv`: compound identifiers, SMILES, measurements, assay, and source fields.
- `seeds.rds`: every selected database column, including nested fields and R types.
- `seeds.smi`: one SMILES per line, ordered like the CSV, without a header or IDs.
- `selection.txt`: random seed, UTC save time, database/table, ordering, and R/RNG version details.

Existing run folders are preserved. REINVENT4 source and the checkpoint are
downloaded, and seed preparation updates the shared Mol2Mol sampling configuration.
The first 60-attempt MPS batch is complete. Import its outputs with the separate
R script:

```sh
Rscript scripts/generation/import_generated.r runs/2026-12-12_03-20-53.983620Z
```

This creates `generated_candidates` in `celiac.duckdb`, retaining CSV row order
as `candidate_index` within each `run_id`. Rows include generated and input SMILES,
parent ChEMBL/activity/assay IDs from the saved seed CSV, Tanimoto similarity,
generation NLL, and import provenance. The script requires exact parent SMILES
matches and rejects repeat imports of the same run without changing existing rows.
It keeps all exported structures, including seed-identical outputs, for traceability.
The first run's 55 candidates are imported, with all six parent compounds'
activity and assay links verified against `tg2_measurements`.

## Prepare candidates for screening

Run the separate filter script from the project root:

```sh
Rscript scripts/screening/filter_candidates.r runs/2026-12-12_03-20-53.983620Z
```

R reads the imported run, calls `candidate_properties.py` using RDKit in the
existing Conda environment, and saves per-candidate results in `candidate_filters`.
`generated_candidates` remains unchanged. Re-running refreshes only the selected
run's checks. The `screening_candidates` SQL view joins eligible structures to
their generation scores and parent links across all filtered runs.

Only invalid/empty structures, seed-identical structures, and duplicate generated
structures are excluded. Identity uses canonical isomeric SMILES against every
structure in that run's saved `seeds.csv`; it preserves stereochemistry, charge,
fragments, and tautomers. Duplicate selection retains the earliest CSV candidate
index within each run. This is structural novelty relative to the six seeds,
not a check against all known compounds.

Calculated properties are molecular weight, calculated logP, TPSA, hydrogen bond
donors/acceptors, rotatable bonds, formal charge, fragment count, and unassigned
tetrahedral stereocenters. PAINS and Brenk pattern matches, multiple fragments,
nonzero formal charge, and unassigned stereocenters are review flags. They do not
automatically exclude candidates or establish activity/toxicity; electrophilic
groups may be intentional in this covalent-inhibitor project. Property thresholds
are not used as rejection rules. See [RDKit descriptors](https://www.rdkit.org/docs/GettingStartedInPython.html#descriptor-calculation)
and [filter catalog documentation](https://www.rdkit.org/docs/source/rdkit.Chem.rdfiltercatalog.html).

The run folder receives:

- `candidate_checks.csv`: all imported candidates, properties, flags, and exclusion reasons.
- `screening_candidates.csv`: eligible candidates with their parent links and scores.
- `screening_candidates.smi`: eligible canonical SMILES in the same order as the CSV.

The first run retains 54 of 55 structures, excluding one seed match; 47 retained
structures have review flags. Warhead review now routes 39 carbonyl-Michael
motif matches toward the class-matched 9BC2 reference; the remaining 15 need
separate binding-mode/reactivity review. Motif matches do not establish activity.
The original review flags remain in force.

The historical DON control is **2Q3Z**; the active carbonyl-Michael reference is
now **9BC2**. Original 2Q3Z coordinates are in `tools/2Q3Z/` as PDB
and mmCIF files; `source.txt` records URLs and SHA-256 checksums. Author chain A
is TG2 and author chain X is its seven-residue inhibitor. The deposited covalent
link joins Cys277 SG to atom CE of ONL residue X3. The native inhibitor in this
structure remains the reference for historical DON redocking controls.

Inspect and extract working coordinate files using base R (no new packages):

```sh
Rscript scripts/target/prepare_target.r
```

`prepare_target.r` defaults to 2Q3Z. Outputs are grouped under `tools/2Q3Z/inspection/`:

- `tg2_chain_A.pdb`: protein ATOM records without waters or sulfates.
- `reference_inhibitor_chain_X.pdb`: the complete inhibitor, including ONL and
  terminal ACE/NH2 groups, in its observed bound geometry.
- `inspection.txt`: summary and outstanding preparation issues.
- `atom_inventory.csv`, `missing_residues.csv`, `missing_atoms.csv`, and `links.csv`:
  coordinate inventory, depositor-reported gaps, and covalent-link details.
- `binding_site_residues.csv`: protein residues with observed heavy atoms within
  6 Å of the inhibitor, including flags for reported missing atoms.

Atom serials, coordinates, and alternate locations are preserved. Internal LINK
and CONECT records are retained only when their atoms belong to the same extract;
the protein–inhibitor bond remains documented in the original structure and report.
The original PDB and mmCIF files are unchanged. No missing atoms are modeled,
hydrogens added, protonation assigned, or covalent chemistry restored by this step.

The active 2Q3Z inspection reports 32 missing residues, no deposited missing-atom
entries, and no alternate-location atom records. Residues 267–276 are observed.
Five deposited sequence conflicts remain recorded for review. The separated
inhibitor is a bound-adduct coordinate fragment, not a chemically restored free
ligand. Next, review the remaining structural gaps and sequence conflicts, then
prepare protonation and covalent chemistry before native-inhibitor redocking.

The earlier 3S3P source and its inspection outputs remain in `tools/3S3P/` for
comparison. Its inspection found 83 missing residues and 37 residues with missing
atoms, including incomplete Lys176/Arg317 side chains near its inhibitor. To inspect
that historical structure explicitly in R:

```r
source("scripts/target/prepare_target.r")
prepare_target("tools/3S3P/3S3P.pdb")
```

Compare the downloaded 2Q3Z reference with 3S3P:

```sh
Rscript scripts/target/compare_targets.r
```

`tools/2Q3Z/` contains the original PDB/mmCIF files and their download provenance.
The base-R comparison checks direct UniProt P21980 residue numbering and aligns
identical observed chain-A C-alpha positions. It fits globally and separately on
an 8 Å observed-residue shell around the 3S3P inhibitor. A 6 Å shell defines the
reference pocket used for completeness comparisons. Alternative C-alpha positions
are selected by occupancy, then label; other alternate atoms count as present
across conformers and still require review before receptor preparation.

Outputs live together in `tools/target_comparison/3S3P_vs_2Q3Z/`:

- `comparison.txt`: methods, counts, sequence conflicts, and remaining decisions.
- `residue_comparison.csv`: coverage and missing standard heavy atoms for positions 1–687.
- `pocket_comparison.csv`: pocket residues, the 267–276 gap, and catalytic residues.
- `ca_alignment.csv`: aligned residue pairs and positional differences.
- `2Q3Z_pocket_aligned.pdb`: visualization copy in the reference coordinate frame.

The comparison found 606 identical paired C-alpha positions with global RMSD
0.667 Å; the local 44-position fit has RMSD 0.827 Å. All 24 observed reference-pocket
residues have complete standard heavy-atom sets in 2Q3Z, compared with 22 in 3S3P.
2Q3Z also resolves all ten residues 267–276. Five observed residue identities
differ between the structures; none are in the defined reference pocket.
These results supported the earlier switch to 2Q3Z for the DON controls. They do not
verify electron-density quality, assign protonation, or validate docking. The
comparison script only compares structures; it does not transplant atoms or
change original coordinates. Preparation uses the original 2Q3Z coordinate frame
and its own bound inhibitor (author chain X), rather than the aligned visualization copy.

## Selected docking method and validation gate

The selected starting method is **Meeko preparation + AutoDock-GPU tethered
covalent docking**, following the [Meeko tethered-docking workflow](https://meeko.readthedocs.io/en/develop/tutorial3.html).
Installation and compatibility checks are complete. The current 9BC2
Michael-adduct benchmark passes 5/5 seeds with the original engine score; every
first-ranked pose is within 1.35 Å of native. Earlier DON controls and rejected
method-development trials remain recorded below and in the recovery report.

- Use the original 9BC2 coordinate frame: protein author chain A and inhibitor
  author chain E. Preserve the five-character CCD component A1ALE and its
  deposited Cys277 SG–A1ALE E3 CD Michael-product bond. Historical DON targets
  retain their own atom mappings and chemistry.
- Test the Apple Silicon OpenCL build from the [official AutoDock-GPU releases](https://github.com/forlilab/AutoDock-GPU/releases)
  before preparing a production batch. This backend is separate from Mol2Mol's MPS backend.
- Keep docking dependencies in the dedicated project-local Conda environment, `.conda/docking`.
  Store the engine under `tools/AutoDock-GPU/` and future workflow scripts under
  `scripts/docking/`. Record versions, checksums, settings, and random seeds;
  keep local user paths redacted.

The current benchmark redocks the native 9BC2 Michael adduct. Use five fixed
random seeds (11, 23, 37, 53, 71), randomizing ligand torsions while retaining
only the attachment constraints required by the tethered method. Do not use the
observed ligand pose as the sole starting conformation.

The initial project acceptance criterion is a symmetry-aware ligand heavy-atom
RMSD of **2.0 Å or less among the five highest-ranked distinct poses in at least
four of the five seed runs**. Use a verified atom mapping to the observed native
inhibitor, evaluate in the fixed receptor coordinate frame, and exclude added
cysteine anchor/dummy atoms from the ligand RMSD. Do not independently superpose
the predicted ligand onto the reference. Report top-ranked and best-of-five
RMSDs and failures for every seed. Check bond orders, valence, charges, and
attachment geometry before accepting a benchmark result. These thresholds are
our declared working benchmark, not an efficacy criterion.

Passing establishes pose-recovery performance for this known, tethered complex;
it does not establish reaction kinetics, TG2 inhibition, or transferability to
other reactive groups. Before screening generated candidates, classify their
reactive groups and define supported Cys277 adduct chemistry. Route candidates
without a supported covalent reaction to a separate assessment rather than
forcing an attachment. Keep docking scores separate from generation NLL.

**Current status:** the 250-search class-matched 9BC2 test passes 5/5 for both
first-ranked and top-five recovery. `runs/redocking.toml` and
`tools/docking/active_reference.json` select this reference. The 2Q3Z/3S3J DON
experiments are controls, not a basis for forcing DON chemistry onto generated
molecules. Candidate-specific adduct sites and stereochemistry must still be
prepared and reviewed; no candidate-affinity ranking or efficacy is established.

## Installed docking toolchain

The dedicated project-local environment is `.conda/docking`. It contains Meeko
0.8.0, RDKit, Molscrub, ProDy 2.6.1, Gemmi, AutoGrid4, and CCTBX/Reduce2. The official
AutoDock-GPU v1.6 Apple Silicon executable lives under `tools/AutoDock-GPU/bin/`;
Reduce2's pinned geometry-restraint library is under `tools/geostd/`.
The environment occupies about 1.3 GB and the restraint data about 1.9 GB.
Downloaded tools, reference datasets, and the environment are excluded from Git.

Run tools through the launcher, which selects the environment, configures the
restraint library, includes the docking engine on PATH, and redacts local user paths:

```sh
bash scripts/docking/run.sh autodock_gpu --help
bash scripts/docking/run.sh mk_prepare_ligand.py --help
```

Recreate the Python/Conda environment on Apple Silicon with the pinned export:

```sh
conda env create --prefix .conda/docking -f environment.docking.lock.yml
```

`environment.docking.yml` is the shorter dependency specification. ProDy requires
`setuptools <81` because it imports `pkg_resources`. Meeko, ProDy, and Molscrub
are installed with pip inside Conda to avoid conflicting ProDy metadata in the
Conda package; ProDy was compiled natively for Apple Silicon. The pinned export records all
installed package versions/builds, including pip dependencies. Engine and restraint
download URLs, revisions, and recorded hashes are in `tools/docking/toolchain_sources.json`.
The engine release API provides no independent asset checksum; its SHA-256 is
recorded locally. Every official smoke-test fixture was verified against its Git blob hash.

Repeat the compatibility checks with:

```sh
bash scripts/docking/run.sh python scripts/docking/check_compatibility.py
```

On this Mac, all checks passed: Meeko CLI/tethered-option availability, RDKit-to-Meeko
ligand conversion, Molscrub conformer generation, Reduce2 hydrogen addition to a
synthetic dipeptide, Meeko receptor preparation, AutoGrid map generation, and
AutoDock-GPU docking on the Apple M3 Pro through OpenCL. The docking example
uses the upstream 1STP fixture, not TG2 or a generated candidate. Re-running the checks creates local, Git-ignored results and redacted logs in
`tools/docking/compatibility/`. These disposable outputs are not kept in the repository. This confirms toolchain compatibility, not the
native-inhibitor pose-recovery benchmark or candidate efficacy.


## Native 2Q3Z redocking input preparation

Run the preparation workflow from R:

```sh
Rscript scripts/docking/prepare_redocking.r --target 2Q3Z
```

The R entry point calls the installed tools through `prepare_redocking.py`.
Inputs come from the original 2Q3Z PDB/mmCIF, including the deposited component
bond dictionary. The native product is modeled as the peptide linked by a single
thioether bond from Cys277 SG to ONL X3 CE; it is not the unreacted DON precursor.
The five inhibitor stereocenters and five trans peptide bonds are checked.
All C(=O)–N bonds are now explicitly rigidified with Meeko SMARTS; this includes
the tertiary amides leading into proline. New benchmarks reject inputs with
rotatable amides and check that rigid peptide dihedrals survive docking. The
initial archived preparation predates this correction.

Outputs are grouped under `tools/2Q3Z/redocking/`:

- `protein_H.pdb`: hydrogenated protein intermediate used for preparation.
- `receptor_rigid.pdbqt`: rigid receptor with the movable Cys277 portion excluded.
- `native_adduct_bound.sdf` and `native_atom_mapping.csv`: observed heavy-atom
  reference and atom identities for RMSD analysis (46 inhibitor atoms plus three
  cysteine-fragment atoms, with the latter excluded from ligand RMSD).
- `native_adduct_start.sdf` and `adduct_flex.pdbqt`: an independent conformer and
  tethered docking input; the starting inhibitor RMSD is approximately 9.85 Å
  in the fixed receptor frame. CA/CB tether positions are retained.
- `protonation_states.csv` and `preparation.json`: residue templates, provenance,
  model assumptions, software versions, and validation results.
- `grids/`: generated AutoGrid maps, excluded from Git together with local logs,
  working files, and the large receptor JSON. They are regenerated by the workflow.

Reduce2 optimizes hydrogens and side-chain flips; Meeko supplies Gasteiger template
charges. All 5,186 protein heavy atoms and the backbone coordinates are retained.
Binding-site atom positions are checked allowing equivalent element/label swaps;
Cys370/Cys371 retain disulfide CYX templates. Internal gap boundaries keep internal
residue templates rather than acquiring extra ionic termini. The 32 missing
residues remain unmodeled and the five deposited sequence conflicts are retained.

This is an initial protonation model, not a pKa calculation. Reduce2 selected HIP
for His335, recorded explicitly for later protonation sensitivity review. Waters
and sulfates are omitted in this initial dry-receptor setup. These assumptions
must be considered before interpreting docking scores or screening candidates.
The manifest distinguishes prepared inputs from benchmark validation: inputs are
ready, redocking has been performed, and native pose recovery has not passed.

Checks can be repeated after preparation with:

```sh
bash scripts/docking/run.sh python tests/test_redocking_preparation.py
```


## Historical native 2Q3Z benchmark results

Run the five-seed benchmark through its R entry point:

```sh
Rscript scripts/docking/run_redocking.r --preparation-dir tools/2Q3Z/redocking/diagnostics/amide_rigidified --output-base tools/2Q3Z/redocking/benchmarks
```

The shared settings live in `runs/redocking.toml`. Each seed runs 50 independent
Lamarckian genetic-algorithm searches, with a population of 150, caps of 2,500,000
evaluations and 42,000 generations, and 300 local-search iterations. Heuristics
and autostop are disabled. All three engine RNG integers are recorded per seed.
The independent starting conformer is approximately 9.85 Å from the bound pose.

The initial run completed all 250 searches on Apple M3 Pro OpenCL. Results are in
`tools/2Q3Z/redocking/benchmarks/2026-12-17_20-16-06.662439Z/`:

| Seed | Top-ranked RMSD (Å) | Best top-five distinct RMSD (Å) | Pass (≤2 Å) |
| --- | ---: | ---: | --- |
| 11 | 4.52 | 2.14 | No |
| 23 | 4.55 | 2.20 | No |
| 37 | 4.28 | 1.52 | Yes |
| 53 | 4.45 | 2.71 | No |
| 71 | 4.28 | 2.23 | No |

**Result: failed (1/5 successful seeds; 4/5 required).** Seed 11 sampled a
1.73 Å pose below the top five distinct ranks; seeds 23, 53, and 71 sampled no
pose within 2 Å. These observations warrant checking both sampling and ranking;
they do not identify a single cause. His335 HIP and the dry receptor remain
explicit initial model assumptions.

`benchmark.json` records settings, engine commands, input hashes, model assumptions,
and script hashes. `pose_metrics.csv` contains all 250 poses; `seed_metrics.csv`
contains per-seed outcomes. `poses/` contains the five highest-ranked distinct
poses per seed. Raw engine outputs and logs stay local and are excluded from Git.
Scores are the engine's reported estimated docking energies, not measured affinity.

Analysis reconstructs each adduct, checks stereochemistry, fixed CA/CB anchors,
and the SG–CE bond, then computes symmetry-corrected RMSD over the 46 inhibitor
heavy atoms in the fixed receptor frame, without superposition. Poses are ranked
by ascending reported energy and greedily clustered at 2 Å ligand RMSD before
selecting five distinct representatives. Added cysteine atoms are excluded.

Reanalyze saved raw outputs without rerunning docking with:

```sh
bash scripts/docking/run.sh python scripts/docking/run_redocking.py --analyze-only tools/2Q3Z/redocking/benchmarks/2026-12-17_20-16-06.662439Z
bash scripts/docking/run.sh python tests/test_redocking_rmsd.py
```

The initial preparation failed validation. The corrective experiment below
passes the native top-five criterion. No generated candidate was docked in
either benchmark; supported candidate adduct chemistry still needs assessment.


## Diagnosing the initial redocking failure

The peptide-geometry audit identified a preparation defect: Meeko's default
torsion tree left the two tertiary peptide amides leading into proline rotatable.
All five top-scoring poses twisted at least one of these bonds to approximately
−82° to −84°, versus the observed trans geometry near 180°. Of 250 poses, 234
had at least one peptide dihedral more than 30° from trans. This 30° audit flag
is separate from the unchanged 2 Å pose-recovery criterion. The original checks
covered starting peptide geometry and output stereochemistry but missed output
amide geometry; the RMSD-only 1/5 outcome is not sufficient chemical validation.

Run the audit, native-pose scoring control, and isolated corrective experiment:

```sh
Rscript scripts/docking/diagnose_redocking.r --run-amide-control
```

`diagnose_redocking.py` writes geometry and per-residue RMSD tables under
`tools/2Q3Z/redocking/diagnostics/`. The control retains the same starting SDF,
receptor, grids, seeds, 50 searches per seed, search limits, ranking, and acceptance
criterion. Only the two amide torsions are removed (21 → 19 torsions). The isolated
`amide_rigidified/` preparation uses relative links to unchanged baseline inputs;
results are timestamped under `diagnostics/benchmarks/`. Baseline artifacts remain
unchanged. Raw engine files and logs are excluded from Git.

The native-pose scoring control gives −20.56 kcal/mol with unoptimized added
hydrogens. Meeko's two-anchor alignment can rotate the complete molecule about
the anchor axis, so the control explicitly restores the deposited frame and
checks a rigid-transform residual below 0.002 Å before scoring. This transform is
only for constructing the scoring control; benchmark RMSDs never fit the poses.
The raw native score is not a relaxed-native energy and cannot establish that
protonation or a particular interaction caused the failure.

In flexres-only docking, the reported zero intermolecular energy does not mean
receptor maps were ignored: map interactions of flexible atoms enter the internal
energy total. This is confirmed in the
[AutoDock-GPU v1.6 scoring implementation](https://github.com/forlilab/AutoDock-GPU/blob/v1.6/host/src/processresult.cpp#L406).

Regression checks for amide rigidity and the native scoring frame:

```sh
bash scripts/docking/run.sh python tests/test_redocking_amides.py
```


The amide-rigidified control completed another 250 searches and **passed 4/5**:

| Seed | Best top-five distinct RMSD (Å) | Pass (≤2 Å) |
| --- | ---: | --- |
| 11 | 1.82495 | Yes |
| 23 | 2.00188 | No |
| 37 | 1.88664 | Yes |
| 53 | 1.92641 | Yes |
| 71 | 1.90594 | Yes |

Settings and search budgets were unchanged; only the two amide torsions were
removed. All five seeds now sampled at least one pose below 2 Å, compared with
two seeds initially. Seed 23 still fails the top-five representative criterion:
its best sampled pose is 1.59 Å, but its best selected representative is 2.00188 Å.
The threshold was not rounded or relaxed. All 250 corrected poses retain the
fixed peptide dihedrals, with no trans-deviation audit flags above 30°.

The score-ranked first pose is still approximately 8.22 Å from native for seeds
23, 37, and 53. Thus the correction demonstrably improves recovery and meets the
declared top-five gate, while first-pose ranking remains unreliable. This does
not isolate the effects of His335 protonation, missing waters, or rigid fragment
geometry; these assumptions remain candidates for later sensitivity controls.

The complete corrective run is under
`tools/2Q3Z/redocking/diagnostics/benchmarks/2026-12-17_20-31-29.332281Z/`.
`diagnostics/diagnosis.json` links both runs and the native score control;
`baseline_peptide_geometry.csv` and `amide_control_peptide_geometry.csv` retain
all pose dihedrals, with per-residue RMSDs in the corresponding residue tables.

A repeat of the corrected benchmark can select the isolated preparation without
copying the shared TOML:

```sh
bash scripts/docking/run.sh python scripts/docking/run_redocking.py --preparation-dir tools/2Q3Z/redocking/diagnostics/amide_rigidified --output-base tools/2Q3Z/redocking/diagnostics/benchmarks
```


## Agreed plan for diagnosing pose ranking

Recorded 2026-12-17. The amide-rigidified native benchmark meets the existing
4/5 top-five recovery criterion, but first-ranked poses remain unreliable.
**Executed:** pose comparison and constrained torsion-space relaxation/rescoring
of 11 structures, fixed-pose HIP/HID/HIE sensitivity, and an internal-score
ablation across all 250 poses. Results and remaining work are recorded below.

1. Compare the deposited native adduct with each seed's top-ranked pose and its
   best sampled native-like pose from the corrected benchmark. Record source
   pose IDs and scores, per-residue displacements, clashes, peptide geometry,
   ligand strain, and receptor contacts, including hydrogen bonds. Native RMSD
   labels diagnose this benchmark; they must not become a candidate-ranking rule.
2. Relax and rescore the reference and selected poses using the same treatment.
   Keep the receptor model, atom typing, charges, covalent attachment, fixed
   CA/CB anchors, and rigid peptide geometry consistent. Record the optimizer,
   restraints, convergence limits, and scoring settings before running the
   comparison. Report both scores and coordinate changes before/after relaxation;
   keep optimization energies distinct from docking scores. Do not compare the
   earlier unrelaxed native score directly with differently treated poses.
3. Test His335 protonation as a separate controlled change: compare the current
   charged HIP model with chemically plausible neutral HID/HIE alternatives.
   Rebuild the corresponding receptor charges and grids, retain the same ligand
   treatment and search settings, and assess both contacts and pose ranking.
   Treat these as sensitivity experiments, not a pKa determination.
4. If ranking remains poor, evaluate an alternative scoring method compatible
   with the covalent adduct and tether constraints. Check it on additional
   suitable experimental complexes before using it to rank generated candidates.

Use the corrected run at
`tools/2Q3Z/redocking/diagnostics/benchmarks/2026-12-17_20-31-29.332281Z/`
as the reference. Preserve both completed benchmarks and change one factor at a
time. Keep the original ≤2 Å, top-five, ≥4/5 acceptance criterion unchanged;
report top-ranked recovery and score differences as additional outcomes.
Save diagnostic scripts under `scripts/docking/`, results in separate named or
timestamped folders under `tools/2Q3Z/redocking/diagnostics/`, and provenance,
settings, input hashes, and source pose identities with each result. Keep local
user paths redacted and raw engine logs excluded from Git.

The 54 generated candidates remain unscreened while ranking diagnostics and
supported candidate adduct chemistry are assessed.


## Executed ranking diagnostics

The complete report and score-decomposition figure are in
[the ranking diagnostic report](tools/2Q3Z/redocking/diagnostics/ranking/2026-12-17_21-46-06.864825Z/report.md).
The native reference plus each seed's first-ranked and closest sampled poses
were refined identically from supplied zero-offset populations with mutation
and crossover disabled. The receptor, CA/CB anchors, bond lengths, and peptide
amides stay fixed; this is constrained torsion-space optimization without
harmonic positional restraints. Geometry and score-reproduction checks passed.

Local refinement did not correct the misranking. In seeds 23, 37, and 53, the
wrong first poses have receptor-map terms 3.27–3.99 kcal/mol worse than the
closest sampled poses, but internal terms 3.89–5.49 kcal/mol more favorable.
The internal term outweighs the receptor preference. These are model score
components, not measured binding energies. Native and generated conformers
retain different fixed bond/angle and rigid-fragment geometry, which remains
another model limitation.

His335 HIP/HID/HIE sensitivity on the same refined poses changed scores by at
most 0.09 kcal/mol and did not reverse those three preferences. All atoms outside
His335 and the grid geometry were verified unchanged. This control does not
predict pKa or replace a new docking benchmark for another protonation model.

Removing the internal term as a diagnostic reranking of all 250 poses improved
first-pose recovery from 1/5 to 3/5 and top-five recovery from 4/5 to 5/5. No
weights were fitted and the original RMSD threshold/clustering were retained.
This ablation omits intramolecular penalties and has **not** been adopted as a
candidate-screening score. Independent validation of a covalent-compatible
alternative scoring treatment remains outstanding; generated candidates remain
unscreened.

Reproduce the analyses through their R entry points:

```sh
Rscript scripts/docking/analyze_ranking.r
Rscript scripts/docking/analyze_protonation.r tools/2Q3Z/redocking/diagnostics/ranking/2026-12-17_21-46-06.864825Z
Rscript scripts/docking/ablate_internal_score.r
```

`runs/ranking.toml` records comparison inputs, refinement limits, and contact
criteria. Ranking outputs are timestamped under `diagnostics/ranking/`, His335
controls under `diagnostics/protonation/`, and the map-only ablation under the
corrected benchmark's `receptor_map_ablation/`. Metrics, input identities,
refined poses, provenance, and the comparison figure are retained; raw engine
files and logs are Git-ignored and user paths are redacted.

Repeat the focused scoring/restart/geometry checks with:

```sh
bash scripts/docking/run.sh python tests/test_ranking_analysis.py
```


## External ranking validation: completed, failed

The proposed receptor-map-only score was tested on **3S3J**, a different
DON-derived covalent TG2 inhibitor, with the frozen settings in
`runs/validation.toml`. All 250 new searches completed. The original 2 Å,
top-five, 4/5 criterion was retained.

| Score | Top-one recovery | Top-five recovery | Required top-five result |
| --- | ---: | ---: | --- |
| Original total | 0/5 | 1/5 | Fail |
| Receptor maps only | 1/5 | 1/5 | Fail |

Only seed 71 sampled any pose within 2 Å (one pose at approximately 1.05 Å).
The other four seeds sampled none, so rescoring their existing poses cannot meet
the recovery requirement. A terminal-carboxylate symmetry robustness check also
leaves the 1/5 outcome unchanged. The replacement score is not adopted for
screening; its improvement on 2Q3Z did not transfer to this external test.

The receptor required 120 missing sidechain atoms across 29 residues, including
Arg317 near the pocket. Repairs use the retained N/CA/CB frames from 2Q3Z and
rotamer sampling against protein atoms only. Existing heavy coordinates were
preserved during repair and observed backbone coordinates after preparation.
This is an external-inhibitor test with a template-repaired receptor, not fully
independent receptor validation. Unresolved loops, dry-receptor treatment, fixed
fragment geometry, and the initial His335 HIP assignment remain model assumptions.

[Full validation report and per-seed results](tools/3S3J/validation/2026-12-17_22-08-29.276006Z/report.md)
include source checksums, product-chemistry checks, repairs, metrics, and selected
poses. Preparation failures are retained separately; no score weights or
acceptance thresholds were tuned to the docking results. Raw engine logs and
large working files are excluded from Git, and local user paths are redacted.

```sh
Rscript scripts/docking/validate_ranking.r
Rscript scripts/docking/validate_ranking.r --analyze-only tools/3S3J/validation/2026-12-17_22-08-29.276006Z
Rscript scripts/docking/validate_ranking.r --carboxylate-symmetry-check tools/3S3J/validation/2026-12-17_22-08-29.276006Z
bash scripts/docking/run.sh python tests/test_external_validation.py
```

The next experimental question is whether the fixed geometry, repaired receptor,
and original search objective prevent sampling the native-like basin. A change
in score ranking alone has not solved the external pose-recovery problem. The
54 generated candidates remain unscreened.


## Class-matched Michael branch: selected and tested

The generated batch has 39 carbonyl-Michael structural motifs, including 38
acrylamide-like structures, and zero DON-like motifs. The published TG2
Michael-adduct structure [9BC2](https://www.rcsb.org/structure/9BC2) therefore
provides a more relevant native benchmark for this branch than DON-specific
controls. This is a reference-selection rationale, not proof that warhead class
alone caused the different outcomes across crystal complexes.

The 9BC2 run completed 250 GPU searches with unchanged seeds, search limits,
ranking, and the original 2 Å/top-five/4-of-5 criterion. All five **first-ranked**
poses recover the native ligand at 1.34–1.35 Å. Exact reanalysis reproduces all
250 pose records. No DON head/contact restraints, reference-fitted starts, or
experimental replacement score were used in this successful test.

[Results and complete investigation](tools/docking/recovery_review/report.md)
record successful and rejected trials, source hashes, the recovery figure,
chemical-class review, and limitations. The receptor required 52 missing
sidechain atoms across 16 residues. Repairs preserve observed atoms and use
identity-matched reference residues, including Val224 from 3S3J rather than the
Gly224 sequence conflict in 2Q3Z. Missing whole residues, dry-receptor treatment,
and the initial His335 HIP assignment remain model assumptions. One native
complex does not validate general affinity ranking or drug efficacy.

The shared entry points now use the selected reference:

```sh
Rscript scripts/docking/prepare_redocking.r
Rscript scripts/docking/run_redocking.r
Rscript scripts/screening/classify_warheads.r
```

The authoritative ligand chemistry comes from mmCIF because A1ALE has a
five-character CCD identifier. Preparation is implemented in
`prepare_michael_reference.py`; the common evaluator derives ligand counts,
link atoms, and stereocenters from its atom mapping. The shared TOML retains
one configuration rather than a separate copy for each run.

The 39 structural motif matches still require reaction-site/adduct review,
including any new stereocenters, before docking. The other 15 candidates need
separate binding-mode/reactivity assessment. Existing review flags are retained;
this step neither docks nor excludes generated structures.

## Candidate adduct preparation

Run the preparation phase through R, using the existing docking Conda environment:

```sh
Rscript scripts/docking/prepare_candidate_adducts.r
```

`runs/adducts.toml` selects the generation run and conformer settings. Each
invocation writes a timestamped directory under the run's
`docking_readiness/adducts/`, with `adduct_review.csv`, `product_hypotheses.sdf`,
and a hashed `preparation.json`. Each product retains the parent candidate,
assay provenance, original review flags, reaction-site atom indices, and an
explicit mapping for the three added cysteine anchor atoms. Reference receptor
and grid files stay shared with 9BC2 rather than being copied per candidate.

The first completed preparation created **49 site/stereoisomer product
hypotheses for 39 candidates**. Of these, **32 inputs covering 25 candidates**
have independently embedded, minimized SDF and tethered PDBQT files. These pass
graph/stereochemistry roundtrip, fixed-amide, and unique reaction-site checks.
No observed ligand coordinates seed their conformations; only protein CA/CB
anchors set the coordinate frame.

The other **17 hypotheses covering 14 candidates** are held for unspecified
parent stereochemistry, multiple possible addition sites, or a non-amide
acceptor requiring review beyond the validated amide reference. Their 2D
products are retained without generating docking inputs. The 15 candidates
without this motif remain in the separate reactivity review. New stereocenters
are enumerated; unspecified parent stereochemistry is not silently assigned.

These are neutral keto-thioether hypotheses with input protonation/tautomers
retained. Existing alerts, product chemistry, and protonation still need review;
`prepared_pending_chemistry_review` is not approval or evidence of binding.
The preparation phase itself performs no candidate docking or affinity ranking.

[Preparation results and review queue](runs/2026-12-12_03-20-53.983620Z/docking_readiness/adducts/2026-12-18_02-01-20.116738Z/report.md)

The subsequent chemistry review recommends **16 candidates / 21 variants for
consideration in a first pilot**, defers 23 candidates for preparation/chemistry
work, and retains 15 on the separate-method route. The subsequent exploratory
pilot uses this reviewed set. The review catches additional protonation, relative ring
stereochemistry, frozen-amide rotamer, and ring-closure issues beyond the initial
file-validity checks. Original prepared inputs remain unchanged.

```sh
Rscript scripts/docking/review_candidate_adducts.r
```

[Chemistry review, candidate decisions, and structure sheets](runs/2026-12-12_03-20-53.983620Z/docking_readiness/adducts/2026-12-18_02-01-20.116738Z/reviews/2026-12-18_02-19-32.377243Z/report.md)

## Exploratory candidate docking against 9BC2

The first pilot completed **950 searches: 19 unique adduct products × five
seeds × ten searches**, using AutoDock-GPU v1.6 on the Apple M3 Pro OpenCL
device. These products represent all **21 reviewed variants / 16 candidates**.
Candidates 6 and 39 produce identical saturated products after reaction removes
their alkene geometry, so each shared product was docked once while retaining
both provenance links. The 23 deferred and 15 separate-method candidates were
not included.

```sh
Rscript scripts/docking/dock_candidates.r
```

`runs/candidate_docking.toml` selects the chemistry review and explicitly sets
the ten-search exploratory budget; other search settings and seeds come from
the shared `runs/redocking.toml`. Receptor/grid files remain shared with the
passed 9BC2 native benchmark. The runner verifies hashes before execution and
saves each completed job under a timestamped `docking/` directory in the
generation run. Use `--resume <run-directory>` for interrupted execution or
`--analyze-only <run-directory>` to reanalyze existing engine results.

All 950 reconstructed poses passed graph, stereochemistry, anchor, covalent
bond, rigid-amide, and map-boundary checks. None exceeded the configured severe
heavy-atom overlap cutoff. These checks do not establish native pose accuracy:
candidate crystal poses are unknown. Cross-seed clustering uses fixed-frame,
symmetry-corrected RMSD within each product, without superposition. Scores and
pose consistency remain separate from generation NLL and biological potency.

[Exploratory results, seed consistency, pose files, and score-variability figure](runs/2026-12-12_03-20-53.983620Z/docking/2026-12-18_02-29-24.736389Z/report.md)

## Representative-pose inspection and follow-up shortlist

```sh
Rscript scripts/docking/inspect_candidate_poses.r
```

Inspection covers all 95 seed winners plus competing representatives: **101
poses and 28 cluster representatives**, with atom-level receptor contacts,
directional N/O hydrogen-bond candidates, and three orthographic pocket views.
The 13/19 repaired-residue proximity flags resolve to **11/19 best poses with
direct rebuilt-atom contacts**, all involving Glu329 CD/OE2. Candidate 12 stereo
02 and candidate 41 contact observed atoms in repaired residues, rather than
the rebuilt atoms themselves. Hydrogen-bond geometry uses the actual docked
polar H coordinates; these are contact hypotheses, not measured binding energies.

The recommended follow-up is **6/39 and 12 as primary groups, with 53 as a
bulkier comparison**. Retaining both product stereoisomers gives six unique
adducts and eight provenance-linked variant records. Candidate 39 remains an
alias of the same saturated products as 6. The selected products have recurring
five-seed pose families and no direct rebuilt-atom contacts in the inspected
poses. This lowers one specific model concern; it does not establish binding.

Candidates 30/48/55 retain unresolved competing modes. Candidate 29 is a useful
His335/Glu329 sensitivity control, and 32/44 are a useful matched stereochemical
pair near rebuilt Glu329. Neither favorable scores nor missing detected
hydrogen bonds establish activity or inactivity. Inspection saves a recommendation
and launches no additional docking.

[Inspection report, shortlist, atom-level evidence, and molecular views](runs/2026-12-12_03-20-53.983620Z/docking/2026-12-18_02-29-24.736389Z/inspection/2026-12-18_02-55-20.144985Z/report.md)

## Paired shortlist follow-up

```sh
Rscript scripts/docking/followup_shortlist.r
```

`runs/shortlist_followup.toml` selects the six unique adducts and the paired
sampling protocol. Each original preparation and a checked independent
ETKDG/MMFF preparation receives five fresh seeds and 50 searches per seed:
**12 conditions, 60 jobs, 3,000 searches**. The receptor, maps, scoring function,
and other search limits remain shared with the validated 9BC2 reference. Both
stereoisomers and the duplicate candidate-6/39 provenance links are retained.
Use `--resume <follow-up-directory>` for an interrupted run, or
`--analyze-only <follow-up-directory>` to reanalyze existing results.

All 3,000 poses passed chemistry/geometry QC and the severe-overlap screen.
Exact reanalysis reproduced 121 scientific files. Of the six products, three
are preparation-sensitive, one ranking-sensitive, and one sampling-inconsistent.
Candidate 12 stereo 01 has a shared leading cluster in all five seeds under both
preparations, but its independently prepared winners lie 2.065–2.071 Å from the
pilot, just outside the 2 Å cutoff; the leading poses from the two preparations
are 1.86 Å apart. This is limited agreement, not proof of a new binding mode or
unqualified reproduction of the pilot.

The comparison distinguishes genuine changes in frozen tertiary-amide
orientations from symmetry-equivalent nitrogen-branch relabeling. These are
associated preparation differences, not proof of causation. A controlled
ensemble of supported amide rotamers and rigid-ring conformers is the next
corrective step before further score-based prioritization. The study still
does not establish candidate affinity, reaction kinetics, or drug efficacy.

[Paired-preparation results, contact persistence, and pose overlays](runs/2026-12-12_03-20-53.983620Z/docking_followup/2026-12-18_04-29-53.507005Z/report.md)


## Shortlist ligand ensemble

```sh
Rscript scripts/docking/prepare_ligand_ensemble.r
```

`runs/ligand_ensemble.toml` defines the finite amide/ring-core preparation panel
and a planned sampling budget. The completed panel covers 16 symmetry-distinct
amide assignments with 32 new inputs, retaining all 12 historical preparations
as controls. Independent artifact validation checks all 44 inputs, their source
hashes, stereochemistry, amide assignments, anchors and rigid-amide exports.
Four focused tests verify symmetry reduction, core comparison and budget allocation.

The balanced 9BC2 comparison has now completed 3,000 candidate searches plus a
250-search native control. The preparation script itself does not launch docking.
The panel truncates additional sampled core clusters and does not establish
complete conformer coverage, binding affinity or causal isolation of one geometry variable.

[Ensemble preparation, validation and docking plan](runs/2026-12-12_03-20-53.983620Z/docking_ensembles/2026-12-18_16-01-53.201425Z/report.md)


## Balanced ensemble docking

```sh
Rscript scripts/docking/dock_ligand_ensemble.r
```

`runs/ensemble_docking.toml` selects the frozen ensemble plan and shared search
settings. The runner executes the five fresh native-control jobs first and
requires the original 4/5 top-five, 2 Å recovery gate before starting candidates.
It uses the existing Conda environment and Apple M3 Pro OpenCL GPU. Each unique
adduct receives 100 searches per seed across five seeds, balanced by amide
assignment and then input member. Native controls add 250 searches: **225 jobs,
3,250 searches total**. Resume an interrupted batch with `--resume <run-directory>`.

Analyze a completed run without launching docking:

```sh
Rscript scripts/docking/report_ensemble_docking.r runs/2026-12-12_03-20-53.983620Z/docking_ensemble_runs/2026-12-18_16-16-16.689977Z
```

The completed run passes native recovery 5/5, with first-ranked RMSD
1.34–1.35 Å. All 3,000 candidate poses pass the existing chemistry, geometry and
severe-overlap checks. Pooled leading-family support reaches at least 4/5 seeds
for five products, but only **candidate 53 stereo 01** retains a shared leading
family in both new geometry panels (5/5 seeds each). This is finite-panel pose
consistency, not affinity or pose-accuracy validation. The other five products
remain geometry/sampling sensitive. Individual amide states can have recurring
families even when their pooled score ranking changes.

Candidate 6/39 stereo 01 and candidate 53 stereo 02 have pooled winners contacting
rebuilt Glu329 atoms in 5/5 seeds. The completed Glu329 sensitivity comparison below tests those families against
two alternate distal tips, with fresh native controls and identical ligand inputs.
Candidate 53 remains the bulkier comparison group; its score does not establish
higher affinity. Raw engine logs are ignored by Git; checked poses, QC tables,
figures and provenance manifests are retained.

[Ensemble docking results and contact audit](runs/2026-12-12_03-20-53.983620Z/docking_ensemble_runs/2026-12-18_16-16-16.689977Z/report.md)


## Glu329 distal-tip sensitivity

```sh
Rscript scripts/docking/glu329_sensitivity.r
```

`runs/glu329_sensitivity.toml` defines the original receptor and two constrained
Glu329 tip alternatives. Observed atoms through CG stay fixed; only rebuilt
CD/OE1/OE2 coordinates change in each docking receptor. Charges and types remain
identical. Protein-H HG2/HG3 rotate with the missing tip. The alternatives use
CCTBX library chi2/chi3 targets from the family nearest the observed chi1, with
protein-only clash screening. Neither native nor candidate poses select them.
This tests missing-tip uncertainty without changing protonation or other residues.

The completed **2,550-search** experiment includes **750 native searches** and
**1,800 candidate searches**, all on the Apple M3 Pro GPU. Each receptor passes
the original native top-five recovery gate **5/5**, including first-ranked
recovery 5/5. Each of three products has a matched pair of unchanged input
geometries within its previously winning amide assignment; every input receives
20 searches for each of five fresh, paired seeds under every qualified receptor.
All 1,800 candidate poses pass chemistry/geometry QC and the severe-overlap screen.

The original families for **6/39 stereo 01** and **53 stereo 02** recover in
5/5 and 4/5 first-ranked baseline seeds, respectively, but are absent from all
clean raw outputs under both alternate tips (0/5 seeds each). The **53 stereo 01**
comparison retains its original leading family in 5/5 first-ranked seeds under
all receptors. These are sensitivity results for modeled pose families rather
than compound activity measurements.

Other input geometries retain different families in 5/5 seeds under all three
receptors: **6/39 stereo 01 core 02**, **53 stereo 02 core 01**, and both tested
cores of **53 stereo 01**. Each core-panel comparison uses its own baseline
reference; entries need not denote the same family across cores. These alternatives
remain conditional hypotheses for strain and contact review, with smaller per-input
budgets than the earlier paired study. The full amide ensemble was not rerun.

Resume interrupted docking with `--resume <run-directory>`. Reanalyze completed
results without launching docking:

```sh
Rscript scripts/docking/report_glu329_sensitivity.r runs/2026-12-12_03-20-53.983620Z/receptor_sensitivity/2026-12-18_16-53-07.740123Z
```

[Native gates, paired family recovery, raw-pose score gaps and contact audit](runs/2026-12-12_03-20-53.983620Z/receptor_sensitivity/2026-12-18_16-53-07.740123Z/report.md)

The completed strain/contact audit below evaluates these receptor-stable
alternative-input families before confirmation planning.


## Strain and observed-atom contact audit

```sh
Rscript scripts/docking/audit_strain_contacts.r
```

`runs/strain_contacts.toml` selects the completed receptor comparison and a
finite, same-amide-orbit reference protocol. This audit uses existing docking
outputs: **60 winners from four receptor-stable panels plus 30 tip-sensitive
input controls**. It runs no new docking and installs no packages. All 90 poses
have converged hydrogen-only and two local MMFF94 relaxation branches, with
true stereochemistry, amide assignment and fixed-atom checks. The independent/
prepared reference panel contains 31 conformers, including 24 fresh-seed ETKDG
references. Pose-relaxation branches also enter the sampled reference pool.

The contact audit uses original docked polar hydrogens and atom-level provenance.
All stable panels have zero contacts to rebuilt atoms or repositioned observed
atoms, and no severe inspected overlaps. **6/39 stereo 01 core 02** retains the
observed-position **N5→Gln276 OE1** geometric hydrogen-bond candidate in **5/5 seeds
under every receptor**. None of the three stable 53 panels has a geometric N/O
hydrogen-bond candidate under the audit criteria; their contacts are mainly packing.

| Stable input panel | Median capped-adduct sampled-reference penalty (kcal/mol) |
|---|---:|
| 6/39 stereo 01 core 02 | 18.6 |
| 53 stereo 01 core 01 | 25.4 |
| 53 stereo 02 core 01 | 28.2 |
| 53 stereo 01 core 02 | 39.3 |

These are vacuum MMFF94 deformation diagnostics within each chemical product and
amide orbit. They exclude protein stabilization, solvent and entropy and retain
the artificial cysteine cap. They are not affinity estimates or a universal
pass/fail test. Hydrogens are optimized with docked heavy atoms fixed; subsequent
branches fix either CA/CB or CA/CB/SG. Fresh unconstrained evaluations exclude
restraint energy. The three-cap branch finds a lower local basin in 25/90 cases,
so differences between branches cannot isolate a cysteine-cap energy. Both
branches are retained, and no global-minimum claim is made.

For 6/39 core 02, approximately 6.9 kcal/mol of its median 18.6 kcal/mol burden
is already present in the prepared input; docking adds about 11.7 kcal/mol in
this model. The report separates prepared-input and docking-added energy, local
release, residual basin excess and all seven MMFF term components. Energies are
not added to docking scores or converted to populations. Contacts are not
recomputed on the vacuum-relaxed structures.

```sh
Rscript scripts/docking/report_strain_contacts.r runs/2026-12-12_03-20-53.983620Z/strain_contacts/2026-12-18_20-14-47.261806Z
```

Ten focused checks pass, including two numerical replays from original pose
coordinates, energy decomposition closure, chemical identity, fixed atoms,
source-pose provenance and observed-contact persistence.

[Strain/contact findings, reference pool, energy components and figures](runs/2026-12-12_03-20-53.983620Z/strain_contacts/2026-12-18_20-14-47.261806Z/report.md)

The completed restrained geometry-feasibility test below checks whether
**6/39 stereo 01 core 02** can lower deformation while retaining the observed
Gln276 contact.
Keep 53 stereo 01 core 01 as the bulkier packing comparison; hold the other 53
panels for refinement rather than promoting their raw docking scores.


## Restrained local refinement of 6/39 core 02

```sh
Rscript scripts/docking/refine_core02.r
```

`runs/restrained_refinement.toml` fixes the primary movement window at 0.5 Å,
with 0.25 and 1.0 Å sensitivity windows. Fifteen existing candidate poses
(five paired seeds under three receptors) receive position-only, pocket/no-contact,
contact-steered and contact-then-release tests. Fifteen already-recovered native
poses receive two local-control arms at the primary window: **210 refinements**,
all converged. No docking search or protein movement was performed.

The **primary pocket/no-contact arm passes 5/5 seeds under every receptor**.
The observed-position N5→Gln276 OE1 geometric contact survives without a direct
contact restraint. Median capped-adduct MMFF sampled-reference penalty falls
from **18.6 to 9.9 kcal/mol**; the median decrease is **8.6 kcal/mol**, with a
4.5–9.1 kcal/mol range. Remaining penalties span 9.5–14.3 kcal/mol. Primary
heavy-atom RMSD from the original is 0.370–0.441 Å without fitting; maximum
individual movement is 0.546 Å, within the preset 0.55 Å evaluation allowance.
All primary geometries preserve covalent/chiral/amide checks, have no severe
pocket or intra-adduct overlap, and introduce no contacts to rebuilt or
repositioned observed atoms. Native local geometry controls retain 5/5 under
each receptor, with observed-pose RMSD 1.340–1.374 Å.

The movement bounds are soft flat-bottom restraints. Nine position-only 0.5 Å
endpoints exceed the evaluation allowance by up to about 0.002 Å and remain
failures. One contact-steered 0.25 Å endpoint increases intrinsic energy and
is not jointly feasible. At 1 Å, only 5/15 unsteered pocket endpoints retain the
contact, compared with 15/15 steered endpoints and 11/15 after contact release.
The positive result therefore concerns bounded local compatibility, not a
preferred unrestricted minimum or binding affinity.

Cys CA/CB/SG and the ligand beta carbon stay fixed; the adjacent covalent angle
and amide conformation are constrained and independently checked. Fixed-pocket
virtual points provide steric bumpers, without attractive protein forces,
solvation or entropy. Fresh unconstrained MMFF evaluations exclude restraint
objectives from the reported intrinsic energy. The native local controls begin
near the observed pose and are position-restrained; they are not a new docking
benchmark. Native amides retain their existing input angles, including initial
nonplanarity, rather than being forced to candidate planar targets.

```sh
Rscript scripts/docking/report_core02_refinement.r runs/2026-12-12_03-20-53.983620Z/restrained_refinement/2026-12-18_21-22-33.554419Z
```

[Refinement findings, all preset arms, controls and figures](runs/2026-12-12_03-20-53.983620Z/restrained_refinement/2026-12-18_21-22-33.554419Z/report.md)

The paired exports contain the median eligible baseline primary endpoint
(seed 1511), selected without a contact restraint, and its matched unrefined
heavy geometry. Both preserve candidate-6/39 provenance and the fixed covalent
frame. The paired experiment below now checks preparation and fresh-seed
recovery of those exports.

## Fresh-seed redocking of the refined/control pair

The matched 6/39 stereo 01 inputs were re-prepared with Meeko and independently
checked for graph/stereochemistry, covalent tether, rigid amides, original
receptor frame and actual polar-H Gln276 geometry. Meeko's uniform tether
rotation was reversed with a proper rigid transform; internal fit errors were
below 0.001 Å and final frame errors below 0.0013 Å. Atom types, charges and
torsion definitions are identical between the two prepared inputs.

`runs/paired_redocking.toml` fixes five fresh paired seeds and 50 searches per
seed/input/receptor. All **2,250 GPU searches** are complete: 750 native controls
and 1,500 candidate searches under the baseline and two existing Glu329 models.
All native models recover 5/5; all 1,500 candidate poses pass chemistry/geometry
QC and the existing severe-overlap screen. Docking uses ordinary stochastic
torsion search without a prior population or contact/position restraints.
Frozen ring, amide and bond geometry remains pose-derived, so this is recovery
conditional on the two input geometries, rather than independent generation of
the full molecular geometry or experimental pose validation.

| Input | Baseline family/contact top1 | mm_30 top1 | mp0 top1 | Top-five family, all receptors | Median post-docking MMFF penalty |
|---|---:|---:|---:|---:|---|
| Refined | 5/5 | 5/5 | 4/5 | 5/5 each | 15.4–15.5 kcal/mol |
| Matched unrefined | 5/5 | 5/5 | 5/5 | 5/5 each | about 18.0 kcal/mol |

The refined pair meets the predeclared 4/5 recovery requirement. Its one `mp0`
first-ranked exception (seed 5101) contacts repaired Glu329 atoms, loses the
Gln276 contact and has a 32.5 kcal/mol intrinsic penalty. The target family is
ranked second, just 0.06 kcal/mol behind, with its contact retained and a
15.4 kcal/mol penalty. This is a local ranking sensitivity; it remains reported.

The median paired winner penalty difference is −2.63 kcal/mol (range −3.11 to
+14.45, including the competing winner). Refinement retains a smaller intrinsic
advantage after docking, but its prepared 9.9 kcal/mol penalty rebounds.
Hydrogen-only diagnostics fix every docked heavy atom and use the same sampled
reference; these values are neither binding energies nor added to docking scores.

```sh
Rscript scripts/docking/redock_refined_pair.r
Rscript scripts/docking/report_paired_redocking.r runs/2026-12-12_03-20-53.983620Z/paired_redocking/2026-12-18_22-10-21.035466Z
```

The first command starts a new timestamped experiment; the second only
regenerates analysis of the completed run.

[Paired recovery findings, provenance, contacts, strain and figures](runs/2026-12-12_03-20-53.983620Z/paired_redocking/2026-12-18_22-10-21.035466Z/report.md)

The completed shortlist review below combines these recovery results with the
53 stereo 01 packing-family evidence.


## Current shortlist: recovery, contacts and strain

The current [shortlist pointer](runs/active_shortlist.json) selects the updated
[post-53 comparison and decision report](runs/2026-12-12_03-20-53.983620Z/shortlist_review/2026-12-19_02-31-23.812150Z/report.md)
(superseding the preserved pre-53 snapshot
[`2026-12-18_22-42-01.772343Z`](runs/2026-12-12_03-20-53.983620Z/shortlist_review/2026-12-18_22-42-01.772343Z/report.md)).
This review uses existing checked results; it performs no docking or refinement.

| Priority | Product / retained family | Basis and remaining gap |
|---|---|---|
| 1: `primary_pose_validation` | 6/39 stereo 01, refined core 02 Gln276 alternative | Equal-budget paired redocking (50 searches/seed/input): first-ranked family/contact recovery 5/5, 5/5, 4/5; all top-five 5/5. Median post-docking penalty 15.4–15.5 kcal/mol versus ~18.0 for its matched control (delta −2.63). Strain rebounds from the refined 9.88; one repaired-Glu329 competing winner (`mp0` seed 5101) remains. |
| 2: `co_lead_packing_validation` | 53 stereo 01, refined core 01 | Equal-budget paired redocking (50 searches/seed/input): clean first-ranked recovery 5/5, 5/5, 5/5 across all three receptors and all four frozen references, zero ranking exceptions or rebuilt contacts, and median paired penalty delta −5.19 kcal/mol (refined ~20.2 vs unrefined ~25.4; rebounded from 16.22). No detected observed-position N/O hydrogen bond across all 30 docked winners. |

The priority concerns modeled pose validation, not potency. The MMFF penalties
use separate product-specific sampled references and cannot establish a
binding-energy difference. The source searches also have different seed sets
and budgets (50 searches/seed/input for the 6/39 pair, 20 for the 53 receptor
comparison). Candidate 39 is an alias, and 53 core 02 is a geometry control,
not another compound. Absence of detected hydrogen bonds does not imply inactivity.

All six original shortlist products remain represented in the new
[shortlist JSON](runs/2026-12-12_03-20-53.983620Z/shortlist_review/2026-12-18_22-42-01.772343Z/shortlist.json).
6/39 stereo 02 and both candidate-12 stereoisomers stay on geometry/sampling
review; 53 stereo 02 stays on receptor/strain review. Other initial catalog
products are explicitly not reassessed. Historical inspection and docking
snapshots remain unchanged. Selected prepared inputs and per-receptor recovered
pose files are linked in the machine-readable shortlist and covered by hashes.

```sh
Rscript scripts/docking/review_shortlist.r
```

This reads the sources in `runs/shortlist_review.toml`, creates a timestamped
review and updates `runs/active_shortlist.json`. To reproduce the completed
review in place, with an exact source-hash check:

```sh
Rscript scripts/docking/review_shortlist.r --output runs/2026-12-12_03-20-53.983620Z/shortlist_review/2026-12-18_22-42-01.772343Z
```

The bounded 53 refinement test is now complete, as reported below. The
timestamped shortlist review remains the decision snapshot before this test;
priorities are unchanged pending matched redocking.


## Bounded pocket refinement of 53 stereo 01 core 01

The no-hydrogen-bond-force feasibility test is complete: **90 candidate local
refinements plus 30 native local controls**, all converged. The protocol keeps
the same force constants, convergence limits, covalent frame, amide windows,
0.5 Å primary movement window and 0.25/1.0 Å sensitivity windows as the 6/39
test. Only position-only and pocket/no-contact arms are permitted; contact-force
parameters and contact-steered arms are absent.

The primary pocket-aware arm passes **5/5 seeds under each receptor (15/15)**,
reducing median reference-relative MMFF strain from **25.39 to 16.71 kcal/mol**
(median paired decrease 8.67; endpoint penalties 16.07–22.25). Native local
pocket controls retain the observed family in 5/5 seeds per receptor. Candidate
endpoints retain both the core-01 baseline family and the shared pooled modeled
family below 2 Å without fitting, preserve graph/3D stereochemistry and the
fixed covalent frame, and have no severe overlaps or repaired/repositioned-atom
contacts. Maximum individual motion is 0.532 Å, inside the unchanged soft-window
evaluation allowance of 0.55 Å; maximum pocket overlap is 0.516 Å against a
0.5 Å bumper target and a >1 Å severe-overlap criterion.

All 15 pocket endpoints are jointly feasible at both sensitivity windows too.
Three position-only 0.25 Å endpoints exceed their movement allowance; nine
position-only 1.0 Å endpoints develop severe pocket clashes. They remain failures.
Observed-position Asn333 ND2→ligand atom 5 contact candidates appear after local
refinement in 4/5, 2/5 and 3/5 seeds across receptors. These are posthoc geometric
observations, not forces or selection criteria, and do not meet persistent
contact support under every receptor.

The paired export selects baseline seed 1511 by median intrinsic energy among
eligible primary endpoints. Both SDFs retain candidate-53 provenance and the
common covalent frame. These are locally refined geometries, with no new docking
scores. Their strain cannot be treated as binding energy or compared as affinity
with the post-docking 6/39 result; both the stage and product reference differ.

```sh
Rscript scripts/docking/refine_packing.r
Rscript scripts/docking/report_packing_refinement.r runs/2026-12-12_03-20-53.983620Z/packing_refinement/2026-12-18_22-48-03.938994Z
```

The first command runs a new timestamped local experiment from
`runs/packing_refinement.toml`; the second regenerates its report without
minimization or docking. Native local controls are position-bounded and do not
constitute a new docking validation.

[Refinement report, controls, paired exports, contacts and figures](runs/2026-12-12_03-20-53.983620Z/packing_refinement/2026-12-18_22-48-03.938994Z/report.md)

The matched 53 stereo 01 refined/control fresh-seed redocking is now complete,
as reported below.


## Fresh-seed redocking of the 53 stereo 01 refined/control pair

The matched candidate-53 stereo 01 core 01 inputs (`refined_representative.sdf`
and `unrefined_matched_control.sdf`, seed 1511) were re-prepared with Meeko and
independently checked for graph/stereochemistry, unique Cys277 tether, rigid
amides, preserved amide orbit `[0, 0, 0]`, cap anchors, covalent bond length,
full receptor-frame preservation, and zero severe full-pocket/Cys277 overlaps.
Meeko's uniform tether rotation was reversed with a proper rigid-body
transform (internal fit errors 0.0007 Å refined and 0.0008 Å unrefined; final
frame errors 0.0012 Å and 0.0010 Å). Prepared `adduct_flex.pdbqt` files are
identical outside XYZ coordinates. Preparation-only contact helper score slots
were discarded.

`runs/packing_redocking.toml` fixes five fresh prime seeds (`[6007, 6101, 6203,
6301, 6421]`) and matches the 6/39 budget of 50 searches per seed/input/receptor.
All **2,250 Apple M3 Pro GPU searches** are complete: 750 native controls and
1,500 paired candidate searches under `baseline`, `mm_30`, and `mp0`. All three
native models pass 5/5 (first-ranked recovery 5/5 each, 1.34–1.35 Å). All
1,500 candidate poses pass chemistry/geometry QC and the severe-overlap screen.
No hydrogen-bond contact was required as a gate.

| Receptor | Input | Target top1 / top5 (clean top1) | Unrefined / core-01 / pooled top1 | Winner MMFF penalty median [range], kcal/mol |
|---|---|---|---|---|
| baseline | refined | 5/5 / 5/5 (5/5) | 5/5 / 5/5 / 5/5 | 20.2 [20.1–20.4] |
| baseline | unrefined | 5/5 / 5/5 (5/5) | 5/5 / 5/5 / 5/5 | 25.4 [25.4–25.6] |
| mm_30 | refined | 5/5 / 5/5 (5/5) | 5/5 / 5/5 / 5/5 | 20.2 [20.1–20.5] |
| mm_30 | unrefined | 5/5 / 5/5 (5/5) | 5/5 / 5/5 / 5/5 | 25.4 [25.2–25.6] |
| mp0 | refined | 5/5 / 5/5 (5/5) | 5/5 / 5/5 / 5/5 | 20.2 [19.9–20.7] |
| mp0 | unrefined | 5/5 / 5/5 (5/5) | 5/5 / 5/5 / 5/5 | 25.4 [25.2–25.5] |

There were zero competing-winner exceptions, zero severe overlaps, zero
template-repaired contacts, and zero repositioned-observed contacts across all
30 rank-1 winners (45–50 of 50 raw poses per seed match the target family
within 2 Å). No observed-position geometric N/O hydrogen-bond candidates were
detected across rank-1 winners; the posthoc Asn333 contact seen after local
minimization did not persist after fresh-seed docking.

The prepared refined penalty was **16.22 kcal/mol** versus **25.56 kcal/mol**
for the matched control against the frozen sampled reference
(`88.06 kcal/mol`). Across the 15 matched seed/receptor winner pairs, the
refined-minus-control post-docking MMFF penalty delta has median **−5.19
kcal/mol** (range **−5.61 to −4.50 kcal/mol**). Approximately 5.2 kcal/mol of
the local strain reduction survives fresh-seed docking, while roughly
4.0 kcal/mol rebounds from the prepared refined state. These product-specific
MMFF energies cannot be subtracted against candidate 6/39's separate reference
(`34.98 kcal/mol`) to compare affinity, and are never added to docking scores.

```sh
Rscript scripts/docking/redock_packing_pair.r
Rscript scripts/docking/report_packing_redocking.r runs/2026-12-12_03-20-53.983620Z/packing_redocking/2026-12-19_01-59-02.049796Z
```

The first command starts a new timestamped experiment; the second regenerates
analysis and report artifacts without launching docking (46/46 output files
reproduced byte-for-byte on rerun).

[53 paired recovery findings, sensitivity references, contacts, strain and figures](runs/2026-12-12_03-20-53.983620Z/packing_redocking/2026-12-19_01-59-02.049796Z/report.md)

The updated [shortlist pointer](runs/active_shortlist.json) now selects the
post-53 review snapshot
[2026-12-19_02-31-23.812150Z](runs/2026-12-12_03-20-53.983620Z/shortlist_review/2026-12-19_02-31-23.812150Z/report.md)
([shortlist JSON](runs/2026-12-12_03-20-53.983620Z/shortlist_review/2026-12-19_02-31-23.812150Z/shortlist.json)),
preserving the earlier pre-53 review
[`2026-12-18_22-42-01.772343Z`](runs/2026-12-12_03-20-53.983620Z/shortlist_review/2026-12-18_22-42-01.772343Z/report.md)
unchanged. Reproduce via:

```sh
Rscript scripts/docking/update_shortlist.r --output runs/2026-12-12_03-20-53.983620Z/shortlist_review/2026-12-19_02-31-23.812150Z
```

Next, export the reproducible portfolio candidate deliverable linking
`celiac.duckdb` parent assay/generation provenance with validated docking,
contact, and strain evidence for the two equal-budget validated leads.


## 9BC2 His335 protonation sensitivity of the two validated leads

A controlled His335 `HIP` (+1 baseline) / `HID` (0) / `HIE` (0) comparison
(`runs/his335_sensitivity.toml`) tested the exact prepared refined inputs of
both validated leads (`lead_6_39_refined` and `lead_53_refined`) across five
fresh paired seeds (`[7001, 7103, 7207, 7307, 7411]`, 50 searches/seed/lead/state):
**45 GPU jobs, 2,250 searches total**. Only His335 protonation, atom types,
charges, and AutoGrid maps changed; every non-A335 atom and all 10 His335 heavy
coordinates stayed identical (`0.0 Å` shift).

All three native controls pass **5/5** (first-ranked 5/5 each), all **1,500/1,500**
candidate poses pass chemistry/geometry and severe-overlap QC, and there are
**zero exceptions** across all 30 rank-1 winners:

| Lead | HIP / HID / HIE clean top1 | Gln276 top1 | His335 ≤4 Å / H-bond | Median score Δ (HID / HIE − HIP), kcal/mol | MMFF penalty median (HIP / HID / HIE), kcal/mol |
|---|---|---|---|---|---|
| `lead_6_39_refined` | 5/5 / 5/5 / 5/5 | 5/5 / 5/5 / 5/5 | 0/5 / 0/5 each | +0.00 / +0.01 | 15.41 / 15.41 / 15.50 |
| `lead_53_refined` | 5/5 / 5/5 / 5/5 | n/a | 5/5 / 0/5 each | −0.11 / −0.10 | 20.44 / 20.21 / 20.50 |

This is controlled protonation sensitivity only—not a His335 pKa prediction,
binding free-energy estimate, or cross-compound potency comparison.

```sh
Rscript scripts/docking/his335_sensitivity.r
Rscript scripts/docking/report_his335_sensitivity.r runs/2026-12-12_03-20-53.983620Z/protonation_sensitivity/2026-12-19_03-32-24.922674Z
```

[His335 sensitivity report, receptor table, paired shifts and figures](runs/2026-12-12_03-20-53.983620Z/protonation_sensitivity/2026-12-19_03-32-24.922674Z/report.md)


## Deliverable #1: Reproducible candidate package

Deliverable #1 closes the loop between `celiac.duckdb` (ChEMBL parent assays,
pretrained Mol2Mol generation NLL/Tanimoto, RDKit descriptors/flags) and the
verified 9BC2 docking, Glu329 sensitivity, MMFF strain, shortlist, and His335
protonation sensitivity evidence. It adds the `docking_shortlist_evidence` table
and `portfolio_candidates` SQL view to `celiac.duckdb` without modifying any
existing table, keeping all metrics in separate columns.

```sh
Rscript scripts/docking/export_deliverable.r
Rscript scripts/docking/export_deliverable.r --output runs/2026-12-12_03-20-53.983620Z/deliverable/2026-12-19_04-41-20.061137Z
```

```sql
SELECT priority, product_id, candidate_index, parent_molecule_chembl_id,
       parent_standard_value, generation_nll, glu329_clean_top1,
       his335_clean_top1, post_docking_penalty_baseline_median_kcal_mol
FROM portfolio_candidates
ORDER BY priority NULLS LAST, product_id, candidate_index;
```

Active pointer: [runs/active_deliverable.json](runs/active_deliverable.json).
The export contains 8 candidate rows covering all 6 shortlisted products (3 rows
for the 2 validated leads including the 6/39 alias), representative baseline 3D
pose SDFs and views, CSV/SMI exports, and a hash-verified manifest
(`deliverable.json`). All 10 files reproduce byte-for-byte on rerun.

[Deliverable #1 report, lead tables, pose SDFs, and DuckDB query](runs/2026-12-12_03-20-53.983620Z/deliverable/2026-12-19_04-41-20.061137Z/report.md)
