# Celiac drug discovery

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
| Target structure | Use the experimentally determined human TG2–inhibitor complex, PDB `3S3P`, as the reference for screening candidate poses. | [RCSB PDB 3S3P](https://www.rcsb.org/structure/3S3P) |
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
structures have review flags. Next, review these flags and prepare the TG2 `3S3P`
structure and ligands for a validated, covalent-compatible docking workflow.

The original `3S3P` coordinates are downloaded in `tools/3S3P/` as PDB and
mmCIF files; `source.txt` records their URLs and SHA-256 checksums. Chain A is
TG2 and chain B is the peptide inhibitor. The PDB records a covalent link from
TG2 Cys277 to the inhibitor. These files have not been prepared for docking.

Inspect and extract working coordinate files using base R (no new packages):

```sh
Rscript scripts/target/prepare_target.r
```

Outputs are grouped under `tools/3S3P/inspection/`:

- `tg2_chain_A.pdb`: protein ATOM records without waters or sulfates.
- `reference_inhibitor_chain_B.pdb`: all five inhibitor residues, including the
  nonstandard PHQ and XW1 residues, in their observed bound geometry.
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

Inspection found 83 missing residues, 37 residues with missing atoms, and 10
alternate-location atom records. Two residues with observed atoms within 6 Å of
the inhibitor (Lys176 and Arg317) have incomplete side chains. Residues 267–276
immediately precede Cys277 in sequence but lack coordinates; their spatial
positions cannot be inferred from this file alone. The separated inhibitor is
a bound-adduct coordinate fragment, not a chemically restored free ligand.
Next, assess these gaps and choose a repair or alternative reference strategy
before protonation and covalent redocking validation.
