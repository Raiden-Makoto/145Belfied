"""Audit completed paired searches, fresh seeds, source identity and comparison evidence."""
import csv
import hashlib
import json
import sys
import unittest
from pathlib import Path

from rdkit import Chem

ROOT=Path(__file__).resolve().parents[1]
sys.path.insert(0,str(ROOT/'scripts/docking'))
from dock_candidates import context_for
from prepare_candidate_adducts import plain_smiles
from followup_shortlist import secondary_cis_amides
from run_redocking import symmetry_rmsd


class PairedFollowupOutputs(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        base=ROOT/'runs/2026-12-12_03-20-53.983620Z/docking_followup'
        finished=[p for p in base.glob('*/followup.json') if json.loads(p.read_text())['status']=='complete']
        if not finished:raise RuntimeError('Complete the paired follow-up before checking its output')
        cls.output_dir=sorted(finished)[-1].parent
        cls.state=json.loads((cls.output_dir/'followup.json').read_text())

    def test_scope_and_balanced_fresh_seed_budget(self):
        s=self.state;seeds=set(s['configuration']['seeds'])
        self.assertEqual((s['unique_products'],s['variant_records'],len(s['products'])),(6,8,12))
        self.assertEqual(len(s['executions']),60)
        self.assertEqual(len({(j['product_id'],j['seed']) for j in s['executions']}),60)
        self.assertTrue(all(j['exit_code']==0 for j in s['executions']))
        self.assertEqual(sum(r['poses'] for r in s['product_results']),3000)
        self.assertFalse(seeds & {11,23,37,53,71})
        for original in s['source_products']:
            cases=[p for p in s['products'] if p['canonical_product_id']==original['product_id']]
            self.assertEqual({p['preparation_condition'] for p in cases},{'original','independent'})
            for c in cases:
                self.assertEqual({j['seed'] for j in s['executions'] if j['product_id']==c['product_id']},seeds)

    def test_independent_inputs_preserve_identity_stereo_and_secondary_amides(self):
        for source in self.state['source_products']:
            original=context_for(source)
            alternative=next(p for p in self.state['products'] if p['canonical_product_id']==source['product_id']
                             and p['preparation_condition']=='independent')
            new=context_for(alternative)
            self.assertEqual(plain_smiles(original['molecule']),plain_smiles(new['molecule']))
            self.assertEqual(Chem.FindMolChiralCenters(original['molecule']),Chem.FindMolChiralCenters(new['molecule']))
            self.assertFalse(secondary_cis_amides(new['molecule']))
            rmsd=symmetry_rmsd(original['initial'],new['initial'],original['permutations'],original['ligand_indices'])
            self.assertGreaterEqual(rmsd,2.)

    def test_hashes_and_all_saved_pose_counts(self):
        for p,h in self.state['input_sha256'].items():
            self.assertEqual(hashlib.sha256((ROOT/p).read_bytes()).hexdigest(),h)
        for p,h in self.state['output_sha256'].items():
            self.assertEqual(hashlib.sha256((self.output_dir/p).read_bytes()).hexdigest(),h)
        for case in self.state['products']:
            with (self.output_dir/case['product_id']/'pose_metrics.csv').open() as handle:rows=list(csv.DictReader(handle))
            self.assertEqual(len(rows),250)
            for seed in self.state['configuration']['seeds']:
                self.assertEqual(sum(int(r['seed'])==seed for r in rows),50)

    def test_comparison_covers_both_conditions_without_ranking_away_stereoisomers(self):
        comparison=json.loads((self.output_dir/'comparison.json').read_text())
        self.assertEqual(len(comparison['results']),6)
        self.assertEqual({r['product_id'] for r in comparison['results']},{p['product_id'] for p in self.state['source_products']})
        with (self.output_dir/'winning_pose_profiles.csv').open() as handle:profiles=list(csv.DictReader(handle))
        self.assertEqual(len(profiles),60)
        for r in comparison['results']:
            self.assertEqual(r['total_poses'],500)
            for condition in ('original','independent'):
                self.assertLessEqual(r['pooled_leading_family_top1_seeds'][condition],r['pooled_leading_family_top5_seeds'][condition])
                self.assertLessEqual(r['pooled_leading_family_top5_seeds'][condition],5)
            self.assertLessEqual(r['pilot_contacts_retained_between_preparations'],r['pilot_contact_count'])
        borderline=next(r for r in comparison['results'] if r['product_id']=='candidate_012_site_01_stereo_01')
        self.assertEqual(borderline['assessment'],'cross_preparation_agreement')
        self.assertLess(borderline['between_preparation_leading_pose_rmsd_A'],2.)
        self.assertLess(borderline['pilot_rmsd_top1_ranges']['original']['max'],2.)
        self.assertGreater(borderline['pilot_rmsd_top1_ranges']['independent']['min'],2.)
        self.assertFalse(comparison['new_docking_performed_by_report'])


if __name__=='__main__':unittest.main()
