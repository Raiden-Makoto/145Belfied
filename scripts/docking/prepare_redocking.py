"""Prepare the native 2Q3Z tethered complex; called by prepare_redocking.r."""
import csv
import hashlib
import importlib.metadata
import json
import shutil
import subprocess
import sys
from datetime import datetime, timezone
from pathlib import Path

import gemmi
import numpy as np
from rdkit import Chem
from rdkit.Chem import AllChem, rdMolAlign

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT / "scripts/common"))
from path_privacy import redact_paths

OUT = ROOT / "tools/2Q3Z/redocking"
WORK = OUT / "work"
LOGS = OUT / "logs"
GRIDS = OUT / "grids"
for directory in (OUT, WORK, LOGS, GRIDS):
    directory.mkdir(parents=True, exist_ok=True)
manifest = {"prepared_at_utc": datetime.now(timezone.utc).isoformat(), "ready": False,
    "target": "2Q3Z", "protein_chain": "A", "inhibitor_chain": "X",
    "attachment": "CYS A277 SG--ONL X3 CE (single thioether bond)",
    "method": "Meeko/AutoDock-GPU tethered flexible-sidechain docking",
    "candidate_screening_performed": False, "redocking_performed": False, "steps": []}


def run(name, command, cwd=WORK):
    result = subprocess.run(command, cwd=cwd, text=True, capture_output=True, timeout=300)
    (LOGS / (name + ".log")).write_text(redact_paths(result.stdout + result.stderr))
    if result.returncode:
        raise RuntimeError(f"{name} failed (exit {result.returncode}); see local logs/{name}.log")
    manifest["steps"].append(name)


def write_sdf(path, molecule):
    writer = Chem.SDWriter(str(path))
    writer.write(molecule)
    writer.close()



def validate_preparation():
    """Audit atom identity, chemical graphs, anchors, and receptor template choices."""
    from meeko import PDBQTMolecule, RDKitMolCreate
    native = Chem.SDMolSupplier(str(OUT / "native_adduct_bound.sdf"), removeHs=False)[0]
    start = Chem.SDMolSupplier(str(OUT / "native_adduct_start.sdf"), removeHs=False)[0]
    assert native is not None and start is not None
    assert native.GetNumHeavyAtoms() == start.GetNumHeavyAtoms() == 49
    graph = lambda mol: Chem.MolToSmiles(Chem.RemoveHs(mol), isomericSmiles=True)
    assert graph(native) == graph(start), "Start conformer changes native adduct chemistry/stereochemistry"
    with (OUT / "native_atom_mapping.csv").open() as handle:
        mapping = list(csv.DictReader(handle))
    indices = {(int(row["resno"]),row["atom_name"]):int(row["rdkit_index"])
        for row in mapping if row["chain"] == "X"}
    from rdkit.Chem.rdMolTransforms import GetDihedralDeg
    amides = []
    for resno in range(1,6):
        ids = [indices[(resno,"CH3" if resno == 1 else "CA")],indices[(resno,"C")],
            indices[(resno+1,"N")],indices[(resno+1,"CA")]]
        bound_angle = GetDihedralDeg(native.GetConformer(),*ids)
        start_angle = GetDihedralDeg(start.GetConformer(),*ids)
        assert abs(bound_angle) > 90 and abs(start_angle) > 90, "Native trans peptide geometry changed"
        amides.append({"residues": [resno,resno+1], "native_omega_degrees": bound_angle,
            "start_omega_degrees": start_angle, "state": "trans"})
    restored = RDKitMolCreate.from_pdbqt_mol(
        PDBQTMolecule.from_file(str(OUT / "adduct_flex.pdbqt")), keep_flexres=True)
    assert len(restored) == 1 and restored[0] is not None
    assert graph(restored[0]) == graph(native), "PDBQT roundtrip changes the adduct chemical graph"
    polymer = json.loads((OUT / "receptor.json").read_text())
    monomers = polymer["monomers"]
    assert len(monomers) == 655
    for key in ("no_match", "no_mol", "matched_with_H_anomaly", "matched_with_excess_bond"):
        assert not polymer["log"][key], f"Unresolved receptor template issue: {key}"
    assert monomers["A:370"]["residue_template_key"] == "CYX"
    assert monomers["A:371"]["residue_template_key"] == "CYX"
    boundary_ids = [306,309,318,328,406,414,461,472,683]
    states = []
    for key, monomer in monomers.items():
        mol = Chem.JSONToMols(monomer["rdkit_mol"])[0]
        template = monomer["residue_template_key"]
        resno = int(key.split(":")[1])
        if resno in boundary_ids:
            assert template not in ("N"+monomer["input_resname"], "C"+monomer["input_resname"]), \
                "An unresolved internal/tail gap was converted into an ionic terminus"
        states.append({"residue": key, "input_resname": monomer["input_resname"],
            "template": template, "formal_charge": Chem.GetFormalCharge(mol),
            "unresolved_gap_boundary": resno in boundary_ids})
    with (OUT / "protonation_states.csv").open("w", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=list(states[0]))
        writer.writeheader(); writer.writerows(states)
    def read_atoms(path):
        result = {}
        for line in path.read_text().splitlines():
            if not line.startswith(("ATOM  ","HETATM")): continue
            if line[76:78].strip() in ("H","D"): continue
            if line[21] != "A" or not line.startswith("ATOM  "): continue
            key = (int(line[22:26]), line[12:16].strip())
            result[key] = np.array([float(line[i:i+8]) for i in (30,38,46)])
        return result
    original = read_atoms(ROOT / "tools/2Q3Z/2Q3Z.pdb")
    hydrogenated = read_atoms(OUT / "protein_H.pdb")
    assert len(original) == 5186 and original.keys() == hydrogenated.keys()
    shifts = {key: float(np.linalg.norm(original[key]-hydrogenated[key])) for key in original}
    ligand_xyz = native.GetConformer().GetPositions()[:46]
    pocket_residues = {key[0] for key, position in original.items()
        if np.min(np.linalg.norm(ligand_xyz-position, axis=1)) <= 6.0}
    def element_index(path):
        return {(int(line[22:26]),line[12:16].strip()):line[76:78].strip()
            for line in path.read_text().splitlines() if line.startswith("ATOM  ")
            and line[21] == "A" and line[76:78].strip() not in ("H","D")}
    elements = element_index(ROOT / "tools/2Q3Z/2Q3Z.pdb")
    assert elements == element_index(OUT / "protein_H.pdb")
    reference_positions = {}
    for key, position in original.items():
        reference_positions.setdefault((key[0],elements[key]),[]).append(position)
    max_pocket_shift = 0.0
    for key, position in hydrogenated.items():
        if key[0] not in pocket_residues: continue
        # Chemically equivalent atom-name swaps do not move physical positions.
        nearest = min(np.linalg.norm(position-candidate)
            for candidate in reference_positions[(key[0],elements[key])])
        max_pocket_shift = max(max_pocket_shift,float(nearest))
    assert max_pocket_shift < 0.002, "Preparation changed binding-site heavy-atom positions"
    assert max(shifts[key] for key in shifts if key[1] in ("N","CA","C","O")) < 0.002
    rigid = read_atoms(OUT / "receptor_rigid.pdbqt")
    assert (277,"SG") not in rigid and (277,"CA") not in rigid and (277,"CB") not in rigid
    from peptide_geometry import rotatable_amides
    assert not rotatable_amides(OUT / "adduct_flex.pdbqt"), "Peptide amides must not be docking torsions"
    flexible_text = (OUT / "adduct_flex.pdbqt").read_text()
    flexible_atoms = [line for line in flexible_text.splitlines() if line.startswith(("ATOM  ","HETATM"))]
    for name in ("CA","CB"):
        matches = [line for line in flexible_atoms if line[12:16].strip() == name]
        assert len(matches) == 1
        coordinates = np.array([float(matches[0][i:i+8]) for i in (30,38,46)])
        assert np.linalg.norm(coordinates-hydrogenated[(277,name)]) < 0.003
    types = {line.split()[-1] for line in flexible_atoms}
    grid_lines = (GRIDS / "receptor_rigid.gpf").read_text().splitlines()
    supplied = set(next(line.split()[1:] for line in grid_lines if line.startswith("ligand_types ")))
    assert types <= supplied, "Grid maps do not cover all covalent adduct atom types"
    assert len(list(GRIDS.glob("*.map"))) == len(supplied)+2
    return {"protein_heavy_atoms_preserved": 5186, "protein_residues_matched": 655,
        "adduct_chemical_graph_and_stereochemistry_preserved": True, "peptide_bonds": amides,
        "tether_CA_CB_coordinates_verified": True,
        "cys277_sidechain_removed_from_rigid_receptor": True,
        "Cys370_Cys371_disulfide_templates": "CYX/CYX",
        "His335_template": monomers["A:335"]["residue_template_key"],
        "internal_gap_boundaries": {str(n):monomers[f"A:{n}"]["residue_template_key"] for n in boundary_ids},
        "binding_site_same_element_position_max_shift_angstrom": max_pocket_shift,
        "backbone_coordinates_preserved": True,
        "protein_heavy_atom_max_shift_angstrom": max(shifts.values()),
        "protein_heavy_atoms_shifted_over_0_1_angstrom": sum(d>0.1 for d in shifts.values()),
        "grid_maps": len(list(GRIDS.glob("*.map"))), "adduct_atom_types": sorted(types)}


def main():
    source = ROOT / "tools/2Q3Z/2Q3Z.pdb"
    cif_source = ROOT / "tools/2Q3Z/2Q3Z.cif"
    source_bytes = source.read_bytes()
    lines = source_bytes.decode().splitlines()
    records = [line for line in lines if line.startswith(("ATOM  ", "HETATM"))]
    atoms = []
    for line in records:
        atoms.append({"serial": int(line[6:11]), "name": line[12:16].strip(),
            "resname": line[17:20].strip(), "chain": line[21], "resno": int(line[22:26]),
            "element": line[76:78].strip(),
            "xyz": tuple(float(line[i:i+8]) for i in (30, 38, 46)), "line": line})
    ligand = [atom for atom in atoms if atom["chain"] == "X" and atom["element"] not in ("H", "D")]
    anchors = [next(atom for atom in atoms if atom["chain"] == "A" and
                    atom["resno"] == 277 and atom["name"] == name) for name in ("CA", "CB", "SG")]
    assert len(ligand) == 46, "Expected all 46 native inhibitor heavy atoms"
    selected = ligand + anchors
    block = gemmi.cif.read_file(str(cif_source)).sole_block()
    comp_atoms = {(row[0], row[1]): (row[2], row[3]) for row in block.find(
        "_chem_comp_atom.", ["comp_id", "atom_id", "type_symbol", "pdbx_stereo_config"])}
    comp_bonds = list(block.find("_chem_comp_bond.",
        ["comp_id", "atom_id_1", "atom_id_2", "value_order"]))
    editable = Chem.RWMol()
    atom_index = {}
    for index, item in enumerate(selected):
        atom = Chem.Atom(item["element"])
        atom.SetProp("atom_name", item["name"])
        editable.AddAtom(atom)
        atom_index[(item["chain"], item["resno"], item["name"])] = index
    orders = {"sing": Chem.BondType.SINGLE, "doub": Chem.BondType.DOUBLE,
              "trip": Chem.BondType.TRIPLE, "arom": Chem.BondType.AROMATIC}
    for resno in range(1, 8):
        residue = next(atom["resname"] for atom in ligand if atom["resno"] == resno)
        for row in comp_bonds:
            if row[0] != residue:
                continue
            one = atom_index.get(("X", resno, row[1]))
            two = atom_index.get(("X", resno, row[2]))
            if one is not None and two is not None:
                editable.AddBond(one, two, orders[row[3].lower()])
    for resno in range(1, 7):
        editable.AddBond(atom_index[("X", resno, "C")], atom_index[("X", resno+1, "N")], Chem.BondType.SINGLE)
    for one, two in (("CA", "CB"), ("CB", "SG")):
        editable.AddBond(atom_index[("A", 277, one)], atom_index[("A", 277, two)], Chem.BondType.SINGLE)
    editable.AddBond(atom_index[("A", 277, "SG")], atom_index[("X", 3, "CE")], Chem.BondType.SINGLE)
    native = editable.GetMol()
    conformer = Chem.Conformer(len(selected))
    for index, atom in enumerate(selected):
        conformer.SetAtomPosition(index, atom["xyz"])
    native.AddConformer(conformer)
    Chem.SanitizeMol(native)
    Chem.AssignStereochemistryFrom3D(native)
    assert len(Chem.GetMolFrags(native)) == 1 and Chem.GetFormalCharge(native) == 0
    stereocenters = []
    for resno in (2, 3, 4, 5, 6):
        index = atom_index[("X", resno, "CA")]
        expected = comp_atoms[(selected[index]["resname"], "CA")][1]
        found = native.GetAtomWithIdx(index).GetProp("_CIPCode")
        assert found == expected == "S", f"Native inhibitor stereochemistry mismatch at X{resno}: coordinate CIP={found}, dictionary CIP={expected}"
        stereocenters.append({"resno": resno, "CIP": found})
    native = Chem.AddHs(native, addCoords=True)
    native.SetProp("_Name", "2Q3Z native inhibitor-Cys277 adduct; observed heavy coordinates")
    write_sdf(OUT / "native_adduct_bound.sdf", native)
    with (OUT / "native_atom_mapping.csv").open("w", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=["rdkit_index", "sdf_atom_number", "pdb_serial", "chain", "resno", "resname", "atom_name", "role"])
        writer.writeheader()
        for index, atom in enumerate(selected):
            writer.writerow(dict(rdkit_index=index, sdf_atom_number=index+1, pdb_serial=atom["serial"],
                chain=atom["chain"], resno=atom["resno"], resname=atom["resname"],
                atom_name=atom["name"], role="ligand" if atom["chain"] == "X" else "cysteine_anchor"))

    start = Chem.Mol(native)
    start.RemoveAllConformers()
    params = AllChem.ETKDGv3()
    params.randomSeed = 11
    params.useRandomCoords = True
    assert AllChem.EmbedMolecule(start, params) == 0, "Independent adduct embedding failed"
    ca, cb = atom_index[("A",277,"CA")], atom_index[("A",277,"CB")]
    rdMolAlign.AlignMol(start, native, atomMap=[(ca, ca), (cb, cb)])
    for index in (ca, cb):
        start.GetConformer().SetAtomPosition(index, native.GetConformer().GetAtomPosition(index))
    properties = AllChem.MMFFGetMoleculeProperties(start)
    assert properties is not None
    forcefield = AllChem.MMFFGetMoleculeForceField(start, properties)
    forcefield.AddFixedPoint(ca)
    forcefield.AddFixedPoint(cb)
    minimized = forcefield.Minimize(maxIts=2000)
    assert minimized == 0, "Independent adduct conformer did not converge"
    write_sdf(OUT / "native_adduct_start.sdf", start)
    delta = start.GetConformer().GetPositions()[:46] - native.GetConformer().GetPositions()[:46]
    manifest["initial_ligand_rmsd_angstrom"] = float(np.sqrt(np.mean(np.sum(delta*delta, axis=1))))
    manifest["adduct"] = {"heavy_atoms": len(selected), "ligand_heavy_atoms": 46,
        "formal_charge": 0, "stereocenters": stereocenters, "embedding_seed": 11,
        "chemistry_source": "Local 2Q3Z mmCIF component bond orders plus peptide bonds and deposited thioether link",
        "publication": "https://doi.org/10.1371/journal.pbio.0050327",
        "anchor_model": "Cys277 CA/CB/SG fragment; CA is a capped anchor, not a protein-backbone replacement"}
    protein_lines = [atom["line"] for atom in atoms if atom["chain"] == "A" and atom["line"].startswith("ATOM  ")]
    initial = [line for line in lines if line.startswith(("CRYST1", "SSBOND"))]
    (WORK / "protein_input.pdb").write_text("\n".join(initial + protein_lines + ["TER", "END"]) + "\n")
    inhibitor_pdb = "\n".join(atom["line"] for atom in ligand) + "\nEND\n"
    (WORK / "native_inhibitor.pdb").write_text(inhibitor_pdb)
    run("reduce2", ["mmtbx.reduce2", "protein_input.pdb", "approach=add", "add_flip_movers=True",
                     "output.filename=protein_H.pdb", "overwrite=True"])
    run("receptor", ["mk_prepare_receptor.py", "-i", "protein_H.pdb", "-o", "receptor", "-p", "-g", "-j",
        "-f", "A:277", "--set_template", "A:277=CYS", "--box_enveloping", "native_inhibitor.pdb", "--padding", "8.0"])
    run("adduct", ["mk_prepare_ligand.py", "-i", str(OUT / "native_adduct_start.sdf"),
        "--receptor", "protein_H.pdb", "--rec_residue", "A:CYS:277",
        "--tether_smarts", "[#6]-[#6]-[#16]-[#6]-[#6](=[#8])", "--tether_smarts_indices", "1", "2",
        "--rigidify_bonds_smarts", "[#6](=[#8])-[#7]", "--rigidify_bonds_indices", "1", "3",
        "-o", "adduct_flex.pdbqt"])
    for name in ("receptor_rigid.pdbqt", "receptor_rigid.gpf", "boron-silicon-atom_par.dat"):
        if (WORK / name).exists(): shutil.copy2(WORK / name, GRIDS / name)
    shutil.copy2(WORK / "protein_H.pdb", OUT / "protein_H.pdb")
    shutil.copy2(WORK / "receptor_rigid.pdbqt", OUT / "receptor_rigid.pdbqt")
    shutil.copy2(WORK / "receptor.json", OUT / "receptor.json")
    shutil.copy2(WORK / "adduct_flex.pdbqt", OUT / "adduct_flex.pdbqt")
    run("autogrid", ["autogrid4", "-p", "receptor_rigid.gpf", "-l", "autogrid.glg"], GRIDS)
    assert list(GRIDS.glob("*.maps.fld")) and list(GRIDS.glob("*.map")), "No grid maps produced"
    assert source.read_bytes() == source_bytes, "Original target coordinates changed"
    manifest["source_sha256"] = hashlib.sha256(source_bytes).hexdigest()
    manifest["chemistry_dictionary_sha256"] = hashlib.sha256(cif_source.read_bytes()).hexdigest()
    manifest["versions"] = {name: importlib.metadata.version(name) for name in ("meeko", "rdkit", "cctbx-base", "gemmi")}
    grid_values = {line.split()[0]:line.split()[1:] for line in
        (GRIDS / "receptor_rigid.gpf").read_text().splitlines() if line.strip()}
    manifest["grid"] = {"npts": [int(value) for value in grid_values["npts"]],
        "spacing_angstrom": float(grid_values["spacing"][0]),
        "center_angstrom": [float(value) for value in grid_values["gridcenter"]],
        "padding_angstrom": 8.0, "dielectric_parameter": float(grid_values["dielectric"][0])}
    manifest["validation"] = validate_preparation()
    manifest["protonation_model"] = {
        "approach": "Reduce2 hydrogen addition/local H-bond optimization followed by Meeko Gasteiger template charges",
        "pH_prediction": "No residue pKa/titration calculation; template choices are initial model assumptions",
        "His335": "HIP selected from Reduce2 hydrogens; retain for the initial benchmark and review in protonation sensitivity analysis",
        "missing_loops": "32 deposited residues remain unresolved; internal-residue template padding at gaps avoids extra ionic termini",
        "waters_and_sulfates": "Excluded in the initial dry-receptor model; original structure retained for sensitivity review"
    }
    manifest["readiness_scope"] = "Prepared inputs for initial native pose-recovery benchmark; not validated for candidate screening"
    manifest["ready"] = True


if __name__ == "__main__":
    import argparse
    active_path=ROOT/'tools/docking/active_reference.json'
    active=json.loads(active_path.read_text())['entry'] if active_path.exists() else '2Q3Z'
    parser=argparse.ArgumentParser(description='Prepare the selected validated reference; historical DON preparation remains selectable.')
    parser.add_argument('--target',choices=['2Q3Z','9BC2'],default=active)
    args=parser.parse_args()
    if args.target=='9BC2':
        from prepare_michael_reference import main as prepare_selected
        try:
            prepare_selected()
        except Exception as error:
            print(redact_paths(type(error).__name__+': '+str(error)))
            sys.exit(1)
        sys.exit(0)
    try:
        main()
    except Exception as error:
        manifest["error"] = redact_paths(type(error).__name__ + ": " + str(error))
    (OUT / "preparation.json").write_text(redact_paths(json.dumps(manifest, indent=2)) + "\n")
    print(redact_paths(json.dumps(manifest, indent=2)))
    sys.exit(0 if manifest["ready"] else 1)
