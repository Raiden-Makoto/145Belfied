"""Confirm staged docking fixes only the declared head and preserves chemistry."""
import sys
import unittest
from pathlib import Path

import numpy as np
from rdkit import Chem
from meeko import PDBQTMolecule,RDKitMolCreate

ROOT=Path(__file__).resolve().parents[1]
sys.path.insert(0,str(ROOT/'scripts/docking'))
from probe_native_basin import TorsionTree,cases
from peptide_geometry import rotatable_amides,torsion_bonds
from analyze_ranking import read_atoms


class AnchoredInputChecks(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.output_dir=sorted((ROOT/'tools/docking/anchored_search').glob('*/anchored.json'))[-1].parent
        cls.case=cases()[0];cls.prep=ROOT/cls.case['prep']
        cls.native=Chem.RemoveHs(Chem.SDMolSupplier(str(cls.prep/'native_adduct_bound.sdf'),removeHs=False)[0])
        cls.frames=sorted((cls.output_dir/'2Q3Z/raw').glob('head_*/head_flex.pdbqt'))

    def test_twelve_protein_derived_heads_were_prepared(self):
        self.assertEqual(len(self.frames),12)

    def test_four_head_torsions_removed_and_amides_stay_rigid(self):
        original=torsion_bonds(self.prep/'adduct_flex.pdbqt')
        for path in self.frames:
            actual=torsion_bonds(path)
            self.assertEqual(len(original)-len(actual),4)
            self.assertTrue(actual<=original)
            self.assertEqual(rotatable_amides(path),[])

    def test_no_graph_or_stereochemistry_changes(self):
        expected=Chem.MolToSmiles(self.native)
        for path in self.frames:
            mol=Chem.RemoveHs(RDKitMolCreate.from_pdbqt_mol(PDBQTMolecule.from_file(str(path)),keep_flexres=True)[0])
            self.assertEqual(Chem.MolToSmiles(mol),expected)

    def test_gpu_retains_fixed_head_coordinates(self):
        count=0
        for path in self.frames:
            root=[];inside=False
            for line in path.read_text().splitlines():
                if line=='ROOT':inside=True
                elif line=='ENDROOT':inside=False
                elif inside and line.startswith(('ATOM  ','HETATM')):root.append(int(line[6:11])-1)
            atoms=read_atoms(path);reference=np.array([a['xyz'] for a in atoms])
            log=self.output_dir/'2Q3Z/raw'/f'seed_11_{path.parent.name}.dlg'
            if not log.exists():continue
            parsed=PDBQTMolecule.from_file(str(log),is_dlg=True)
            for xyz in parsed._positions:
                np.testing.assert_allclose(xyz[root],reference[root],atol=.0011);count+=1
        self.assertGreaterEqual(count,60)


if __name__=='__main__':unittest.main()
