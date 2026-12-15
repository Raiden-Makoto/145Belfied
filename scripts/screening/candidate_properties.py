"""RDKit chemistry checks called by filter_candidates.r."""

import csv
import sys

from rdkit import Chem, rdBase
from rdkit.Chem import Crippen, Descriptors, Lipinski, rdMolDescriptors
from rdkit.Chem.FilterCatalog import FilterCatalog, FilterCatalogParams


def canonical_molecule(smiles):
    mol = Chem.MolFromSmiles(smiles) if smiles.strip() else None
    if mol is None or mol.GetNumAtoms() == 0:
        return None, None
    return mol, Chem.MolToSmiles(mol, canonical=True, isomericSmiles=True)


def annotate_candidates(candidates, seed_smiles):
    # Preserve stereochemistry, charge, fragments, and tautomers when comparing.
    seeds = set()
    for smiles in seed_smiles:
        _, canonical = canonical_molecule(smiles)
        if canonical is None:
            raise ValueError(f"Invalid seed SMILES: {smiles!r}")
        seeds.add(canonical)
    if not seeds:
        raise ValueError("No seed structures supplied")

    catalogs = {}
    for name in ("PAINS", "BRENK"):
        params = FilterCatalogParams()
        params.AddCatalog(getattr(FilterCatalogParams.FilterCatalogs, name))
        catalogs[name] = FilterCatalog(params)

    seen = {}
    results = []
    for candidate in sorted(candidates, key=lambda row: int(row["candidate_index"])):
        index = int(candidate["candidate_index"])
        mol, canonical = canonical_molecule(candidate["generated_smiles"])
        valid = mol is not None
        seed_match = valid and canonical in seeds
        duplicate = seen.get(canonical) if valid else None
        if valid:
            seen.setdefault(canonical, index)
        reasons = []
        if not valid:
            reasons.append("invalid_structure")
        if seed_match:
            reasons.append("seed_match")
        if duplicate is not None:
            reasons.append("duplicate_structure")

        result = dict(
            candidate_index=index,
            canonical_smiles=canonical,
            valid_structure=valid,
            seed_match=seed_match,
            duplicate_of_candidate_index=duplicate,
            eligible=not reasons,
            exclusion_reason=";".join(reasons),
            molecular_weight=None, clogp=None, tpsa=None,
            hbd=None, hba=None, rotatable_bonds=None,
            formal_charge=None, fragment_count=None,
            unspecified_stereocenters=None,
            pains_alerts="", brenk_alerts="", review_flags="",
            rdkit_version=rdBase.rdkitVersion, filter_version="1",
        )
        if valid:
            result.update(
                molecular_weight=Descriptors.MolWt(mol),
                clogp=Crippen.MolLogP(mol),
                tpsa=rdMolDescriptors.CalcTPSA(mol),
                hbd=Lipinski.NumHDonors(mol),
                hba=Lipinski.NumHAcceptors(mol),
                rotatable_bonds=Lipinski.NumRotatableBonds(mol),
                formal_charge=Chem.GetFormalCharge(mol),
                fragment_count=len(Chem.GetMolFrags(mol)),
                unspecified_stereocenters=sum(
                    label == "?" for _, label in
                    Chem.FindMolChiralCenters(mol, includeUnassigned=True)
                ),
            )
            flags = []
            for name, catalog in catalogs.items():
                alerts = sorted({entry.GetDescription() for entry in catalog.GetMatches(mol)})
                result[f"{name.lower()}_alerts"] = ";".join(alerts)
                if alerts:
                    flags.append(name.lower())
            if result["fragment_count"] > 1:
                flags.append("multiple_fragments")
            if result["formal_charge"] != 0:
                flags.append("charged")
            if result["unspecified_stereocenters"]:
                flags.append("unspecified_stereochemistry")
            result["review_flags"] = ";".join(flags)
        results.append(result)
    return results


def main():
    input_file, seed_file, output_file = sys.argv[1:]
    with open(input_file, newline="") as handle:
        candidates = list(csv.DictReader(handle))
    with open(seed_file, newline="") as handle:
        seeds = [row["canonical_smiles"] for row in csv.DictReader(handle)]
    results = annotate_candidates(candidates, seeds)
    if not results:
        raise ValueError("No generated candidates supplied")
    with open(output_file, "w", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=list(results[0]))
        writer.writeheader()
        writer.writerows(results)


if __name__ == "__main__":
    main()
