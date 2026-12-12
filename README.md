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

## Current status

The DuckDB import is working. The earlier project notes report that six seed
structures were sourced and a Mol2Mol sampling configuration was prepared.
Seed selection in SQL, R integration, the checkpoint download, model sampling,
and target-based screening are pending.
