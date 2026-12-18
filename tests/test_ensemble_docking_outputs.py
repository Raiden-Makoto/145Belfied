"""Frozen-plan scope, GPU execution provenance and complete ensemble output checks."""
import csv
import json
import sys
import unittest
from collections import Counter,defaultdict
from pathlib import Path

ROOT=Path(__file__).resolve().parents[1];sys.path.insert(0,str(ROOT/'scripts/docking'))
from dock_candidates import sha,verify_hashes
from rdkit import Chem
from prepare_candidate_adducts import plain_smiles


class EnsembleDockingOutputs(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.output_dir=ROOT/'runs/2026-12-12_03-20-53.983620Z/docking_ensemble_runs/2026-12-18_16-16-16.689977Z'
        cls.state=json.loads((cls.output_dir/'docking.json').read_text())
        cls.analysis=json.loads((cls.output_dir/'analysis.json').read_text())

    def test_exact_planned_execution_scope(self):
        self.assertIn(self.state['status'],('complete','complete_with_quality_flags'))
        self.assertEqual(len(self.state['executions']),225)
        self.assertEqual({j['job_id'] for j in self.state['plan']},{e['job_id'] for e in self.state['executions']})
        self.assertEqual(sum(e['runs'] for e in self.state['executions']),3250)
        totals=Counter()
        for j in self.state['plan']:
            if j['role']!='native_reference_control':totals[(j['canonical_product_id'],j['seed'])]+=j['runs']
        self.assertEqual(len(totals),30);self.assertEqual(set(totals.values()),{100})

    def test_gpu_raw_results_and_frozen_inputs(self):
        verify_hashes(self.state['input_sha256']);verify_hashes(self.analysis['input_sha256'])
        for e in self.state['executions']:
            self.assertEqual(e['exit_code'],0)
            verify_hashes({str((self.output_dir/p).relative_to(ROOT)):h for p,h in e['raw_sha256'].items()})
            log=(self.output_dir/e['member_id']/'raw'/f"seed_{e['seed']}.log").read_text()
            self.assertIn('Apple M3 Pro',log)
        verify_hashes({str((self.output_dir/p).relative_to(ROOT)):h for p,h in self.state['output_sha256'].items()})
        self.assertEqual(sha(self.output_dir/'analysis.json'),self.state['analysis_sha256'])

    def test_native_gate_and_candidate_count(self):
        self.assertTrue(self.analysis['native_control_passed'])
        self.assertEqual(len(self.analysis['native_results']),5)
        self.assertGreaterEqual(sum(r['passed'] for r in self.analysis['native_results']),4)
        self.assertTrue(all(r['poses']==50 for r in self.analysis['native_results']))
        with (self.output_dir/'pose_metrics.csv').open() as handle:
            rows=list(csv.DictReader(handle))
        self.assertEqual(len(rows),3000)
        self.assertEqual(Counter(r['product_id'] for r in rows),{r['product_id']:500 for r in self.analysis['results']})
        self.assertEqual(sum(r['chemistry_geometry_valid']=='True' for r in rows),self.analysis['chemistry_geometry_valid_poses'])

    def test_both_new_panels_cover_every_assignment(self):
        ensemble=json.loads((ROOT/self.state['source_ensemble']).read_text())
        for p in ensemble['products']:
            members=[m for m in ensemble['members'] if m['canonical_product_id']==p['product_id'] and m['role']=='new_ensemble_member']
            for core in ('core_01','core_02'):
                self.assertEqual({m['assignment_id'] for m in members if m['member_id'].endswith(core)},
                                 {a['assignment_id'] for a in p['assignments']})
        with (self.output_dir/'winning_poses.csv').open() as handle:
            rows=list(csv.DictReader(handle))
        keys=Counter((r['product_id'],r['view']) for r in rows)
        self.assertEqual(len(keys),30);self.assertEqual(set(keys.values()),{5})
        self.assertFalse(self.analysis['new_docking_performed_by_report'])

    def test_exported_poses_preserve_product_and_candidate_aliases(self):
        ensemble=json.loads((ROOT/self.state['source_ensemble']).read_text())
        files=list((self.output_dir/'representatives').glob('*.sdf'));self.assertEqual(len(files),30)
        products={p['product_id']:p for p in ensemble['products']}
        for path in files:
            poses=list(Chem.SDMolSupplier(str(path)));self.assertGreaterEqual(len(poses),5)
            self.assertLessEqual(len(poses),25)
            self.assertEqual(len({int(m.GetProp('seed')) for m in poses}),5)
            for pose in poses:
                product=products[pose.GetProp('product_id')]
                self.assertEqual(plain_smiles(pose),product['canonical_product_smiles'])
                self.assertEqual(json.loads(pose.GetProp('candidate_aliases')),product['aliases'])
                self.assertIn(pose.GetProp('member_id'),{m['member_id'] for m in ensemble['members']})


if __name__=='__main__':unittest.main()
