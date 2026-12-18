"""Check mechanism-guided physics and use of protein-only prior coordinates."""
import sys
import tempfile
import unittest
from pathlib import Path
import numpy as np
from scipy.optimize._numdiff import approx_derivative

ROOT=Path(__file__).resolve().parents[1]
sys.path.insert(0,str(ROOT/'scripts/docking'))
from mechanistic_search import MechanisticObjective
from probe_native_basin import cases


class MechanisticObjectiveChecks(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.case=cases()[0];cls.protein=ROOT/'tools/2Q3Z/2Q3Z.pdb'
        cls.obj=MechanisticObjective(ROOT/cls.case['prep'],ROOT/cls.case['grid'],cls.protein)

    def test_gradient_matches_numeric_derivative(self):
        angles=np.full(len(self.obj.joints),.03);_,analytic=self.obj.value_gradient(angles)
        numeric=approx_derivative(lambda x:self.obj.value_gradient(x)[0],angles,method='3-point',abs_step=1e-5).ravel()
        np.testing.assert_allclose(analytic,numeric,rtol=2e-4,atol=.005)

    def test_distant_self_contacts_give_no_attractive_reward(self):
        xyz=np.column_stack([np.arange(self.obj.mol.GetNumAtoms())*100.,np.zeros((self.obj.mol.GetNumAtoms(),2))])
        energy,gradient=self.obj.repulsion_gradient(xyz)
        self.assertEqual(energy,0.);np.testing.assert_array_equal(gradient,0.)

    def test_close_nonbonded_atoms_are_penalized_and_pushed_apart(self):
        xyz=np.column_stack([np.arange(self.obj.mol.GetNumAtoms())*100.,np.zeros((self.obj.mol.GetNumAtoms(),2))])
        a,b=self.obj.pairs[0];xyz[a]=[0,0,0];xyz[b]=[self.obj.radius[0]*.5,0,0]
        energy,gradient=self.obj.repulsion_gradient(xyz)
        self.assertGreater(energy,0);self.assertLess(np.dot(gradient[a],xyz[a]-xyz[b]),0)

    def test_protein_only_coordinates_suffice(self):
        line=next(l for l in self.protein.read_text().splitlines() if l.startswith('ATOM  ') and l[21]=='A' and int(l[22:26])==277 and l[12:16].strip()=='SG')
        with tempfile.TemporaryDirectory() as directory:
            path=Path(directory)/'protein_sulfur_only.pdb';path.write_text(line+'\nEND\n')
            obj=MechanisticObjective(ROOT/self.case['prep'],ROOT/self.case['grid'],path)
            np.testing.assert_array_equal(obj.protein_sulfur,self.obj.protein_sulfur)
            np.testing.assert_array_equal(obj.donors,self.obj.donors)

    def test_contact_eligibility_uses_distances_not_native_rmsd(self):
        xyz=self.obj.base.copy();a,b=self.obj.donors;axis=b-a;axis/=np.linalg.norm(axis)
        perpendicular=np.cross(axis,np.array([1.,0.,0.]));perpendicular/=np.linalg.norm(perpendicular)
        xyz[self.obj.oxygen]=(a+b)/2+perpendicular*np.sqrt(2.8**2-np.linalg.norm(a-b)**2/4)
        xyz[self.obj.sulfur]=self.obj.protein_sulfur
        energy,gradient=self.obj.constraint_gradient(xyz)
        self.assertAlmostEqual(energy,0.,places=10)
        xyz[self.obj.oxygen]+=[20,0,0]
        self.assertGreater(self.obj.constraint_gradient(xyz)[0],0)


if __name__=='__main__':unittest.main()
