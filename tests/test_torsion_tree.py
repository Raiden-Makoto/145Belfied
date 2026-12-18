"""Verify branch rotations before using them in reachability or new searches."""
import sys
import unittest
from pathlib import Path

import numpy as np
from scipy.optimize import least_squares
from rdkit import Chem

ROOT=Path(__file__).resolve().parents[1]
sys.path.insert(0,str(ROOT/'scripts/docking'))
from probe_native_basin import TorsionTree,cases


class TorsionKinematics(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        case=cases()[0];cls.native=Chem.RemoveHs(Chem.SDMolSupplier(str(ROOT/case['prep']/'native_adduct_bound.sdf'),removeHs=False)[0])
        cls.tree=TorsionTree(ROOT/case['prep']/'adduct_flex.pdbqt',cls.native)

    def test_zero_offsets_preserve_coordinates(self):
        np.testing.assert_allclose(self.tree.rotate(self.tree.xyz,np.zeros(len(self.tree.branches))),self.tree.xyz,atol=1e-12)

    def test_random_offsets_preserve_bonds_and_both_anchors(self):
        rng=np.random.default_rng(314)
        for _ in range(10):
            moved=self.tree.rotate(self.tree.xyz,rng.uniform(-np.pi,np.pi,len(self.tree.branches)))
            np.testing.assert_allclose(moved[:2],self.tree.xyz[:2],atol=1e-11)
            for bond in self.native.GetBonds():
                a,b=self.tree.heavy[bond.GetBeginAtomIdx()],self.tree.heavy[bond.GetEndAtomIdx()]
                self.assertAlmostEqual(np.linalg.norm(moved[a]-moved[b]),np.linalg.norm(self.tree.xyz[a]-self.tree.xyz[b]),places=10)

    def test_known_reachable_pose_can_be_recovered(self):
        target=self.tree.rotate(self.tree.xyz,np.full(len(self.tree.branches),.15))[self.tree.heavy]
        residual=lambda angles:(self.tree.rotate(self.tree.xyz,angles)[self.tree.heavy]-target).ravel()
        fitted=least_squares(residual,np.zeros(len(self.tree.branches)),max_nfev=100,gtol=1e-9)
        self.assertLess(np.sqrt(np.mean(residual(fitted.x)**2)),1e-5)


if __name__=='__main__':unittest.main()
