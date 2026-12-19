"""Integrity, equal-budget pairing, and lineage checks for the post-53 shortlist update."""
import csv
import io
import json
import sys
import unittest
from pathlib import Path
from statistics import median

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / 'scripts/docking'))
from dock_candidates import sha, verify_hashes
from review_shortlist import P6, P53

PREV = ROOT / 'runs/2026-12-12_03-20-53.983620Z/shortlist_review/2026-12-18_22-42-01.772343Z'
RUN = ROOT / 'runs/2026-12-12_03-20-53.983620Z/shortlist_review/2026-12-19_02-31-23.812150Z'


class ShortlistUpdate(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.review = json.loads((RUN / 'review.json').read_text())
        cls.data = json.loads((RUN / 'shortlist.json').read_text())
        cls.sources = cls.data['source_runs']
        cls.items = {r['product_id']: r for r in cls.data['shortlist']}

    def test_provenance_all_sources_outputs_and_active_pointer(self):
        verify_hashes(self.review['input_sha256'])
        verify_hashes(self.data['source_sha256'])
        verify_hashes({str((RUN / p).relative_to(ROOT)): h for p, h in self.review['output_sha256'].items()})
        pointer = json.loads((ROOT / 'runs/active_shortlist.json').read_text())
        self.assertEqual(pointer['review'], str((RUN / 'review.json').relative_to(ROOT)))
        self.assertEqual(pointer['review_sha256'], sha(RUN / 'review.json'))
        self.assertEqual(pointer['shortlist_sha256'], sha(RUN / 'shortlist.json'))
        self.assertEqual(pointer['previous_review'], str((PREV / 'review.json').relative_to(ROOT)))
        for item in self.items.values():
            for file in item.get('recovered_pose_files', []):
                self.assertIn(file, self.data['source_sha256'])

    def test_previous_frozen_snapshot_is_untouched(self):
        prev_review = json.loads((PREV / 'review.json').read_text())
        verify_hashes(prev_review['input_sha256'])
        verify_hashes({str((PREV / p).relative_to(ROOT)): h for p, h in prev_review['output_sha256'].items()})
        self.assertEqual(self.data['previous_review_sha256'], sha(PREV / 'review.json'))

    def test_all_six_products_retained_with_co_lead_packing_update(self):
        self.assertEqual(len(self.items), 6)
        self.assertEqual(self.data['prioritized_unique_products'], 2)
        self.assertEqual({a['candidate_index'] for a in self.items[P6]['aliases']}, {6, 39})
        self.assertEqual(self.items[P6]['priority'], 1)
        self.assertEqual(self.items[P6]['role'], 'primary_pose_validation')
        self.assertEqual(self.items[P6]['selected_panel'], 'core_02_refined')
        self.assertIn('paired_redocking/2026-12-18_22-10-21.035466Z/inputs/refined', self.items[P6]['selected_input_dir'])

        self.assertEqual(self.items[P53]['priority'], 2)
        self.assertEqual(self.items[P53]['role'], 'co_lead_packing_validation')
        self.assertEqual(self.items[P53]['selected_panel'], 'core_01_refined')
        self.assertIn('packing_redocking/2026-12-19_01-59-02.049796Z/inputs/refined', self.items[P53]['selected_input_dir'])
        self.assertEqual(sum(r['priority'] is None for r in self.items.values()), 4)

        initial_path = next(p for p in self.data['source_sha256'] if p.endswith('/inspection/2026-12-18_02-55-20.144985Z/shortlist.json'))
        initial = json.loads((ROOT / initial_path).read_text())
        self.assertEqual(set(self.items), {r['product_id'] for r in initial['shortlist']})
        self.assertEqual(
            set(self.items) | set(self.data['other_catalog_products']['product_ids']),
            {r['product_id'] for r in initial['all_product_recommendations']},
        )

    def test_equal_paired_budgets_distinct_seeds_and_15_rows(self):
        rows = self.data['comparison_rows']
        self.assertEqual(len(rows), 15)
        self.assertEqual([r['top1_family_seeds'] for r in rows if r['panel'] == 'core_02_refined'], [5, 5, 4])
        self.assertEqual([r['clean_family_and_Gln276_top1_seeds'] for r in rows if r['panel'] == 'core_02_refined'], [5, 5, 4])
        self.assertEqual([r['clean_top1_family_seeds'] for r in rows if r['panel'] == 'core_01_refined'], [5, 5, 5])
        self.assertEqual([r['clean_top1_family_seeds'] for r in rows if r['panel'] == 'core_01_unrefined'], [5, 5, 5])
        self.assertTrue(all(r['top5_family_seeds'] == 5 for r in rows))
        for row in rows:
            expected_budget = 20 if (row['product_id'] == P53 and row['panel'] == 'core_02') else 50
            self.assertEqual(row['runs_per_seed'], expected_budget)
            self.assertEqual(row['winner_count'], 5)

        seeds_6 = set(next(r['seeds'] for r in rows if r['panel'] == 'core_02_refined'))
        seeds_53 = set(next(r['seeds'] for r in rows if r['panel'] == 'core_01_refined'))
        seeds_ctrl = set(next(r['seeds'] for r in rows if r['panel'] == 'core_02'))
        self.assertFalse(seeds_6 & seeds_53)
        self.assertFalse(seeds_6 & seeds_ctrl)
        self.assertFalse(seeds_53 & seeds_ctrl)

    def test_recomputed_penalties_contacts_and_exceptions(self):
        paired_6 = list(csv.DictReader(io.StringIO((ROOT / self.sources['paired_run'] / 'seed_winners.csv').read_text())))
        paired_53 = list(csv.DictReader(io.StringIO((ROOT / self.sources['packing_redocking_run'] / 'seed_winners.csv').read_text())))
        audit = json.loads((ROOT / self.sources['strain_run'] / 'audit.json').read_text())
        strain = json.loads((ROOT / self.sources['strain_run'] / 'report.json').read_text())

        for row in self.data['comparison_rows']:
            if row['product_id'] == P6:
                member = 'unrefined' if row['panel'].endswith('_unrefined') else 'refined'
                own = [json.loads(r['winner']) for r in paired_6 if r['variant_id'] == row['variant_id'] and r['member_id'] == member]
                energy = [r['reference_penalty_kcal_mol'] for r in own]
                profiles = [r['profile'] for r in own]
                self.assertEqual(row['Gln276_top1_seeds'], sum(r['Gln276_contact'] for r in own))
            elif row['panel'] in ('core_01_refined', 'core_01_unrefined'):
                member = 'unrefined' if row['panel'].endswith('_unrefined') else 'refined'
                own = [json.loads(r['winner']) for r in paired_53 if r['variant_id'] == row['variant_id'] and r['member_id'] == member]
                energy = [r['reference_penalty_kcal_mol'] for r in own]
                profiles = [r['profile'] for r in own]
                self.assertEqual(row['observed_N_O_hbond_winners'], 0)
                self.assertIsNone(row['Gln276_top1_seeds'])
                self.assertEqual(row['rebuilt_contact_winners'], 0)
                self.assertEqual(row['modified_observed_contact_winners'], 0)
                self.assertEqual(row['unrefined_control_ref_top1_seeds'], 5)
                self.assertEqual(row['core01_ref_top1_seeds'], 5)
                self.assertEqual(row['shared_pooled_ref_top1_seeds'], 5)
            else:
                own = [r for r in audit['records'] if r['product_id'] == P53 and r['panel'] == 'core_02' and r['variant_id'] == row['variant_id']]
                reference = strain['reference_minima'][P53]['energy_kcal_mol']['total']
                energy = [r['relaxations']['hydrogens_only']['energy_kcal_mol']['total'] - reference for r in own]
                profiles = [r['contacts'] for r in own]
                self.assertEqual(row['observed_N_O_hbond_winners'], 0)
                self.assertIsNone(row['Gln276_top1_seeds'])

            self.assertEqual(row['penalty_kcal_mol'], {'minimum': min(energy), 'median': median(energy), 'maximum': max(energy)})
            self.assertEqual(row['rebuilt_contact_winners'], sum(bool(p['template_repaired_contact_atoms']) for p in profiles))
            self.assertEqual(row['modified_observed_contact_winners'], sum(bool(p['modified_observed_contact_atoms']) for p in profiles))
            self.assertEqual(row['severe_overlap_winners'], 0)

        self.assertEqual(len(self.data['ranking_exceptions']), 1)
        exc = self.data['ranking_exceptions'][0]
        self.assertEqual((exc['variant_id'], exc['seed']), ('mp0', 5101))
        self.assertEqual(self.data['packing_ranking_exceptions'], [])
        self.assertEqual(self.data['packing_posthoc_hbond_observations'], [])
        self.assertAlmostEqual(self.data['matched_53_penalty_delta_kcal_mol']['median'], -5.188665066157256, places=6)
        self.assertFalse(self.data['new_docking_performed'])
        self.assertFalse(self.data['new_refinement_performed'])


if __name__ == '__main__':
    unittest.main()
