"""Known motifs and nonreactive counterexamples for structural routing."""
import sys
import unittest
from pathlib import Path

ROOT=Path(__file__).resolve().parents[1]
sys.path.insert(0,str(ROOT/'scripts/screening'))
from classify_warheads import classify


class WarheadReviewChecks(unittest.TestCase):
    def test_acrylamide_matches_and_saturated_amide_does_not(self):
        result=classify('C=CC(=O)N')
        self.assertTrue(result['michael_reference_class_match'])
        self.assertIn('acrylamide_like',result['motifs'].split(';'))
        self.assertFalse(classify('CCC(=O)N')['michael_reference_class_match'])

    def test_vinyl_sulfone_stays_a_separate_subclass(self):
        result=classify('C=CS(=O)(=O)C')
        self.assertIn('vinyl_sulfonyl',result['motifs'].split(';'))
        self.assertFalse(result['michael_reference_class_match'])

    def test_overlapping_motifs_are_retained(self):
        result=classify('C=CC(=O)NCCS(=O)(=O)C=C')
        self.assertIn('vinyl_sulfonyl',result['motifs'].split(';'))
        self.assertIn('acrylamide_like',result['motifs'].split(';'))
        self.assertTrue(result['michael_reference_class_match'])

    def test_labels_do_not_assign_activity_or_automatically_exclude(self):
        result=classify('CCC(=O)N')
        self.assertEqual(result['route'],'Separate binding-mode/reactivity review')
        self.assertIn('unverified',result['status'])


if __name__=='__main__':unittest.main()
