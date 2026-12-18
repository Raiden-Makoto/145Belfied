"""Check contact chemistry and distinguish atom repair from residue proximity."""
import sys
import unittest
from pathlib import Path
import numpy as np
from rdkit import Chem

ROOT=Path(__file__).resolve().parents[1]
sys.path.insert(0,str(ROOT/'scripts/docking'))
from inspect_candidate_poses import hbond_geometry, atom_origin, feature_atoms


class PoseInspectionChecks(unittest.TestCase):
    def test_hbond_requires_distance_and_direction(self):
        d=np.asarray([0.,0.,0.]);h=np.asarray([1.,0.,0.])
        self.assertTrue(hbond_geometry(d,h,np.asarray([2.8,0.,0.]))[0])
        self.assertFalse(hbond_geometry(d,h,np.asarray([4.,0.,0.]))[0])
        self.assertFalse(hbond_geometry(d,h,np.asarray([0.,2.,0.]))[0])

    def test_repaired_residue_does_not_make_backbone_atom_repaired(self):
        repaired={('A317','NE')};observed={('A317','N'):np.zeros(3),('A317','O'):np.zeros(3)}
        self.assertEqual(atom_origin({'residue':'A 317','name':'N','xyz':np.zeros(3)},repaired,observed),'observed_position')
        self.assertEqual(atom_origin({'residue':'A 317','name':'NE','xyz':np.ones(3)},repaired,observed),'template_repaired')
        self.assertEqual(atom_origin({'residue':'A 317','name':'O','xyz':np.ones(3)},repaired,observed),'modified_observed_position')

    def test_amide_nitrogen_is_not_an_acceptor(self):
        mol=Chem.MolFromSmiles('CC(=O)NCC(F)(F)F');features=feature_atoms(mol)
        nitrogen=next(a.GetIdx() for a in mol.GetAtoms() if a.GetAtomicNum()==7)
        oxygen=next(a.GetIdx() for a in mol.GetAtoms() if a.GetAtomicNum()==8)
        self.assertIn(nitrogen,features['Donor'])
        self.assertNotIn(nitrogen,features['Acceptor'])
        self.assertIn(oxygen,features['Acceptor'])
        self.assertTrue(all(mol.GetAtomWithIdx(i).GetAtomicNum() in (7,8) for i in features['Acceptor']))


if __name__=='__main__':unittest.main()
