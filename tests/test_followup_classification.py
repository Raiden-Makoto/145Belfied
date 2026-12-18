"""Separate shared sampling from shared ranking and genuine preparation agreement."""
import sys
import unittest
from pathlib import Path

ROOT=Path(__file__).resolve().parents[1]
sys.path.insert(0,str(ROOT/'scripts/docking'))
from report_shortlist_followup import classify_support,comparison_context
from dock_candidates import context_for
from rdkit import Chem
import json


class FollowupInterpretation(unittest.TestCase):
    def test_symmetry_normalization_preserves_real_product_stereo(self):
        pilot=json.loads((ROOT/'runs/2026-12-12_03-20-53.983620Z/docking/2026-12-18_02-29-24.736389Z/docking.json').read_text())
        original=context_for(pilot['products'][0]);normalized=comparison_context(original)
        self.assertEqual(Chem.FindMolChiralCenters(original['molecule']),Chem.FindMolChiralCenters(normalized['molecule']))
        self.assertGreaterEqual(len(normalized['permutations']),len(original['permutations']))
        self.assertEqual(normalized['molecule'].GetNumAtoms(),original['molecule'].GetNumAtoms())

    def test_both_preparations_need_support(self):
        self.assertEqual(classify_support({'original':5,'independent':5},{'original':5,'independent':5},.4,
                                         {'original':5,'independent':5},True),'reproduced_pilot_family')
        self.assertEqual(classify_support({'original':5,'independent':0},{'original':5,'independent':0},9.,
                                         {'original':5,'independent':0},True),'preparation_sensitive')

    def test_shared_sampling_is_not_shared_ranking(self):
        self.assertEqual(classify_support({'original':5,'independent':1},{'original':5,'independent':5},4.,
                                         {'original':5,'independent':1},True),'ranking_sensitive')

    def test_shared_cluster_does_not_prove_a_new_mode_or_pilot_success(self):
        self.assertEqual(classify_support({'original':5,'independent':5},{'original':5,'independent':5},.3,
                                         {'original':0,'independent':0},True),'cross_preparation_agreement')
        self.assertEqual(classify_support({'original':5,'independent':5},{'original':5,'independent':5},1.86,
                                         {'original':5,'independent':0},True),'cross_preparation_agreement')
        self.assertEqual(classify_support({'original':5,'independent':5},{'original':5,'independent':5},.3,
                                         {'original':5,'independent':5},False),'pose_quality_issue')


if __name__=='__main__':unittest.main()
