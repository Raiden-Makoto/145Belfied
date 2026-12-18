"""Check the experimental objective independently before interpreting searches."""
import shutil
import sys
import tempfile
import unittest
from pathlib import Path

import numpy as np
from scipy.optimize._numdiff import approx_derivative

ROOT=Path(__file__).resolve().parents[1]
sys.path.insert(0,str(ROOT/'scripts/docking'))
from hybrid_search import HybridObjective
from probe_native_basin import cases
from analyze_ranking import GridTerms,read_atoms


class HybridObjectiveChecks(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.case=cases()[0];cls.prep=ROOT/cls.case['prep'];cls.grid=ROOT/cls.case['grid']
        cls.objective=HybridObjective(cls.prep,cls.grid)

    def test_analytic_torsion_gradient_matches_finite_differences(self):
        obj=self.objective;angles=np.full(len(obj.joints),.03)
        _,analytic=obj.value_gradient(angles)
        numeric=approx_derivative(lambda x:obj.value_gradient(x)[0],angles,method='3-point',abs_step=1e-5).ravel()
        np.testing.assert_allclose(analytic,numeric,rtol=2e-4,atol=.003)

    def test_vectorized_map_sum_matches_existing_interpolator(self):
        obj=self.objective;xyz=obj.base.copy();point=obj.origin+obj.spacing*obj.upper*np.array([.21,.37,.43])
        xyz[obj.map_indices]=point
        expected_atoms=read_atoms(self.prep/'adduct_flex.pdbqt')[2:]
        for atom in expected_atoms:atom['xyz']=point
        expected=float(GridTerms(self.grid).terms(expected_atoms).sum())
        actual,_=obj.map_energy_gradient(xyz)
        self.assertAlmostEqual(actual,expected,places=9)

    def test_outside_map_gradient_pushes_back_toward_box(self):
        obj=self.objective;xyz=obj.base.copy();point=obj.origin+obj.spacing*obj.upper*np.array([.21,.37,.43])
        xyz[obj.map_indices]=point;index=obj.map_indices[0]
        xyz[index,0]=obj.origin[0]+obj.spacing*obj.upper[0]+1
        _,gradient=obj.map_energy_gradient(xyz)
        self.assertAlmostEqual(gradient[index,0],200,places=7)

    def test_full_atom_torsions_preserve_bonds_and_fixed_anchors(self):
        obj=self.objective;rng=np.random.default_rng(21)
        for _ in range(3):
            xyz=obj.positions(rng.uniform(-np.pi,np.pi,len(obj.joints)))
            np.testing.assert_allclose(xyz[obj.pdb_to_full[:2]],obj.base[obj.pdb_to_full[:2]],atol=1e-10)
            for bond in obj.mol.GetBonds():
                a,b=bond.GetBeginAtomIdx(),bond.GetEndAtomIdx()
                self.assertAlmostEqual(np.linalg.norm(xyz[a]-xyz[b]),np.linalg.norm(obj.base[a]-obj.base[b]),places=10)

    def test_reference_coordinates_are_not_required_by_objective(self):
        with tempfile.TemporaryDirectory() as directory:
            folder=Path(directory)
            for name in ['native_adduct_start.sdf','adduct_flex.pdbqt']:shutil.copyfile(self.prep/name,folder/name)
            obj=HybridObjective(folder,self.grid)
            zero=np.zeros(len(obj.joints))
            self.assertAlmostEqual(obj.value_gradient(zero)[0],self.objective.value_gradient(zero)[0],places=9)
            self.assertFalse((folder/'native_adduct_bound.sdf').exists())


if __name__=='__main__':unittest.main()
