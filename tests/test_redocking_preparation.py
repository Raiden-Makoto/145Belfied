"""Run after preparation: bash scripts/docking/run.sh python tests/test_redocking_preparation.py"""
import csv
import hashlib
import json
import unittest
from pathlib import Path

import numpy as np
from rdkit import Chem
from rdkit.Chem.rdMolTransforms import GetDihedralDeg
from meeko import PDBQTMolecule, RDKitMolCreate

ROOT = Path(__file__).resolve().parents[1]
OUT = ROOT / "tools/2Q3Z/redocking"


class PreparedNativeComplex(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.report = json.loads((OUT / "preparation.json").read_text())
        cls.native = Chem.SDMolSupplier(str(OUT / "native_adduct_bound.sdf"), removeHs=False)[0]
        cls.start = Chem.SDMolSupplier(str(OUT / "native_adduct_start.sdf"), removeHs=False)[0]
        with (OUT / "native_atom_mapping.csv").open() as handle:
            cls.mapping = list(csv.DictReader(handle))
        cls.index = {(row["chain"],int(row["resno"]),row["atom_name"]):int(row["rdkit_index"])
                     for row in cls.mapping}

    def test_original_coordinates_and_source_identity(self):
        self.assertTrue(self.report["ready"])
        self.assertIn("redocking_performed",self.report)  # Preparation remains testable after benchmarking.
        source = ROOT / "tools/2Q3Z/2Q3Z.pdb"
        self.assertEqual(hashlib.sha256(source.read_bytes()).hexdigest(), self.report["source_sha256"])
        atoms = {int(line[6:11]):[float(line[i:i+8]) for i in (30,38,46)]
                 for line in source.read_text().splitlines() if line.startswith(("ATOM  ","HETATM"))}
        for row in self.mapping:
            actual=self.native.GetConformer().GetAtomPosition(int(row["rdkit_index"]))
            self.assertLess(np.linalg.norm(np.array(actual)-atoms[int(row["pdb_serial"])]), 0.0002)
        self.assertEqual(sum(row["role"] == "ligand" for row in self.mapping),46)

    def test_product_bonds_and_stereochemistry(self):
        self.assertEqual(self.native.GetNumHeavyAtoms(),49)
        self.assertEqual(Chem.GetFormalCharge(self.native),0)
        self.assertEqual(len(Chem.GetMolFrags(self.native)),1)
        sg=self.index[("A",277,"SG")];ce=self.index[("X",3,"CE")]
        self.assertEqual(self.native.GetBondBetweenAtoms(sg,ce).GetBondType(),Chem.BondType.SINGLE)
        cd=self.index[("X",3,"CD")];od=self.index[("X",3,"OD")]
        self.assertEqual(self.native.GetBondBetweenAtoms(cd,od).GetBondType(),Chem.BondType.DOUBLE)
        for resno in (2,3,4,5,6):
            self.assertEqual(self.native.GetAtomWithIdx(self.index[("X",resno,"CA")]).GetProp("_CIPCode"),"S")

    def test_independent_start_and_lossless_pdbqt(self):
        identity=lambda mol:Chem.MolToSmiles(Chem.RemoveHs(mol),isomericSmiles=True)
        self.assertEqual(identity(self.native),identity(self.start))
        restored=RDKitMolCreate.from_pdbqt_mol(PDBQTMolecule.from_file(str(OUT/"adduct_flex.pdbqt")),keep_flexres=True)
        self.assertEqual(len(restored),1)
        self.assertEqual(identity(self.native),identity(restored[0]))
        ligand_indices=[int(row["rdkit_index"]) for row in self.mapping if row["role"]=="ligand"]
        differences=self.native.GetConformer().GetPositions()[ligand_indices]-self.start.GetConformer().GetPositions()[ligand_indices]
        self.assertGreater(float(np.sqrt(np.mean(np.sum(differences*differences,axis=1)))),2)
        for resno in range(1,6):
            ids=[self.index[("X",resno,"CH3" if resno==1 else "CA")],self.index[("X",resno,"C")],
                 self.index[("X",resno+1,"N")],self.index[("X",resno+1,"CA")]]
            self.assertGreater(abs(GetDihedralDeg(self.start.GetConformer(),*ids)),90)

    def test_protein_model_and_privacy(self):
        audit=self.report["validation"]
        self.assertEqual(audit["protein_heavy_atoms_preserved"],5186)
        self.assertEqual(audit["protein_residues_matched"],655)
        self.assertTrue(audit["backbone_coordinates_preserved"])
        self.assertLess(audit["binding_site_same_element_position_max_shift_angstrom"],0.002)
        self.assertEqual(audit["Cys370_Cys371_disulfide_templates"],"CYX/CYX")
        with (OUT/"protonation_states.csv").open() as handle:
            states=list(csv.DictReader(handle))
        self.assertEqual(len(states),655)
        self.assertEqual(next(row["template"] for row in states if row["residue"]=="A:335"),"HIP")
        text=(OUT/"preparation.json").read_text()
        self.assertNotIn(str(ROOT),text)
        self.assertNotIn(str(Path.home()),text)


if __name__ == "__main__":
    unittest.main()
