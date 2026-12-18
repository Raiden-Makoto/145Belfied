"""Rigid preparation correction and fresh-search recovery classification."""
import sys
import unittest
from pathlib import Path
import numpy as np
ROOT=Path(__file__).resolve().parents[1]
sys.path.insert(0,str(ROOT/'scripts/docking'))
from redock_refined_pair import rigid_fit
from report_paired_redocking import classify

class PairedRecovery(unittest.TestCase):
    def test_proper_rotation_restores_only_frame(self):
        xyz=np.array([[0.,0.,0.],[1.,0.,0.],[0.,2.,0.],[0.,0.,3.],[1.,2.,3.]])
        rotation=np.array([[0.,-1.,0.],[1.,0.,0.],[0.,0.,1.]])
        moved=xyz@rotation+[17.,-23.,4.]
        recovered,translation,error=rigid_fit(moved,xyz)
        self.assertLess(error,1e-10);self.assertAlmostEqual(np.linalg.det(recovered),1.)
        np.testing.assert_allclose(moved@recovered+translation,xyz,atol=1e-12)
        np.testing.assert_allclose(np.linalg.norm(moved[:,None]-moved[None,:],axis=2),np.linalg.norm(xyz[:,None]-xyz[None,:],axis=2))

    def test_reflection_cannot_be_hidden_as_frame_correction(self):
        xyz=np.array([[0.,0.,0.],[1.,0.,0.],[0.,2.,0.],[0.,0.,3.],[1.,2.,3.]])
        reflection=xyz*np.array([-1.,1.,1.])
        rotation,_,error=rigid_fit(reflection,xyz)
        self.assertAlmostEqual(np.linalg.det(rotation),1.)
        self.assertGreater(error,.1)

    def test_sampling_is_separate_from_ranking_and_contact(self):
        self.assertEqual(classify(5,5,5,5),'top_ranked_family_and_contact_recovered')
        self.assertEqual(classify(1,4,5,1),'family_sampled_but_ranking_or_contact_sensitive')
        self.assertEqual(classify(0,0,4,0),'family_sampled_beyond_top_five')
        self.assertEqual(classify(0,0,3,0),'family_recovery_inconsistent')
        self.assertEqual(classify(4,5,5,4,3),'family_sampled_but_ranking_or_contact_sensitive')
        self.assertEqual(classify(5,5,5,0),'family_sampled_but_ranking_or_contact_sensitive')

if __name__=='__main__':unittest.main()
