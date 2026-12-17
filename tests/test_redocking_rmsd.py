"""Fixed-frame RMSD checks; run with the docking environment."""
import importlib.util
import unittest
from pathlib import Path
import numpy as np

ROOT = Path(__file__).resolve().parents[1]
spec = importlib.util.spec_from_file_location("redocking", ROOT/"scripts/docking/run_redocking.py")
redocking = importlib.util.module_from_spec(spec)
spec.loader.exec_module(redocking)


class FixedFrameLigandRMSD(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.context = redocking.analysis_context(ROOT/"tools/2Q3Z/redocking", {"ligand_heavy_atoms":46})
        cls.xyz = cls.context["reference"]

    def distance(self, pose):
        return redocking.symmetry_rmsd(pose,self.xyz,self.context["permutations"],self.context["ligand_indices"])

    def test_exact_and_symmetry_equivalent_poses(self):
        self.assertAlmostEqual(self.distance(self.xyz),0)
        self.assertGreater(len(self.context["permutations"]),1)
        for permutation in self.context["permutations"]:
            self.assertLess(self.distance(self.xyz[permutation]),1e-10)

    def test_translation_is_not_fitted_away(self):
        self.assertAlmostEqual(self.distance(self.xyz+np.array([10.,0.,0.])),10.,places=9)

    def test_rotation_is_not_fitted_away(self):
        rotation=np.array([[0.,-1.,0.],[1.,0.,0.],[0.,0.,1.]])
        self.assertGreater(self.distance(self.xyz@rotation),2.)

    def test_cysteine_fragment_is_excluded(self):
        moved=self.xyz.copy()
        indices=set(range(len(self.xyz)))-set(self.context["ligand_indices"])
        self.assertEqual(len(indices),3)
        moved[list(indices)]+=100
        self.assertAlmostEqual(self.distance(moved),0)

    def test_ligand_atom_displacement_is_counted(self):
        moved=self.xyz.copy()
        moved[self.context["ligand_indices"][0]]+=np.array([1.,0.,0.])
        self.assertAlmostEqual(self.distance(moved),1/np.sqrt(46),places=9)


    def test_near_native_pose_outside_top_five_does_not_pass(self):
        poses=[self.xyz+np.array([shift,0.,0.]) for shift in (3.,6.,9.,12.,15.,0.)]
        ranked,distinct=redocking.rank_distinct_poses(poses,list(range(6)),self.context,2.)
        self.assertEqual(ranked,list(range(6)))
        self.assertEqual(distinct,list(range(6)))
        self.assertGreater(min(self.distance(poses[i]) for i in distinct[:5]),2.)
        self.assertAlmostEqual(min(self.distance(pose) for pose in poses),0.)

    def test_duplicates_do_not_fill_distinct_pose_ranks(self):
        poses=[self.xyz+np.array([4.,0.,0.]),self.xyz+np.array([4.1,0.,0.]),self.xyz]
        ranked,distinct=redocking.rank_distinct_poses(poses,[-10.,-9.,-8.],self.context,2.)
        self.assertEqual(distinct,[0,2])


if __name__ == "__main__":
    unittest.main()
