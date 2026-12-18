"""Verify review coverage, evidence, and the explicit no-docking boundary."""
import hashlib
import json
import unittest
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]


class ReviewOutputAudit(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        base = ROOT / 'runs/2026-12-12_03-20-53.983620Z/docking_readiness/adducts/2026-12-18_02-01-20.116738Z/reviews'
        cls.path = sorted(base.glob('*/summary.json'))[-1]
        cls.review = json.loads(cls.path.read_text())
        cls.candidates = {int(r['candidate_index']): r for r in cls.review['candidate_records']}

    def test_full_coverage_and_no_docking(self):
        self.assertEqual(len(self.candidates), 54)
        self.assertEqual(len(self.review['variant_records']), 32)
        for r in [self.review, *self.candidates.values(), *self.review['variant_records']]:
            self.assertFalse(r['docking_authorized'])
            self.assertFalse(r['docking_performed'])
        for r in self.review['variant_records']:
            self.assertEqual(r['geometry_checks']['technical_issues'], [])

    def test_recommendations_link_to_specific_new_evidence(self):
        for i in (1, 5, 8, 20, 26, 27, 43, 45, 50):
            self.assertEqual(self.candidates[i]['recommendation'], 'defer_pending_preparation')
            self.assertTrue(self.candidates[i]['reasons'])
        self.assertEqual(self.candidates[20]['features']['additional_dependent_ring_sites'], [7, 10])
        pilot = [r for r in self.candidates.values() if r['recommendation']=='consider_for_pilot']
        self.assertEqual(len(pilot), 16)
        self.assertEqual(sum(r['prepared_variant_count'] for r in pilot), 21)
        self.assertTrue(all(not r['reasons'] for r in pilot))

    def test_review_inventory_and_original_manifest_unchanged(self):
        for relative, expected in self.review['output_sha256'].items():
            self.assertEqual(hashlib.sha256((self.path.parent/relative).read_bytes()).hexdigest(), expected)
        prep = ROOT / self.review['preparation'] / 'preparation.json'
        self.assertEqual(hashlib.sha256(prep.read_bytes()).hexdigest(), self.review['preparation_sha256'])


if __name__ == '__main__':
    unittest.main()
