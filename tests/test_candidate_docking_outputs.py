"""Cross-check saved batch results against pose files, scores, and authorization scope."""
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
from run_redocking import symmetry_rmsd


class ExploratoryBatchOutputs(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        base=ROOT/'runs/2026-12-12_03-20-53.983620Z/docking'
        completed=[p for p in base.glob('*/docking.json') if json.loads(p.read_text())['status']=='complete']
        if not completed:raise RuntimeError('Complete the exploratory batch before auditing its outputs')
        cls.manifest=sorted(completed)[-1]
        cls.folder=cls.manifest.parent
        cls.state=json.loads(cls.manifest.read_text())

    def test_scope_budget_unique_execution_and_input_provenance(self):
        state=self.state
        self.assertEqual((state['candidate_count'],state['variant_records'],state['unique_products']),(16,21,19))
        jobs={(r['product_id'],r['seed']) for r in state['executions']}
        self.assertEqual(len(jobs),95)
        self.assertEqual(len(state['executions']),95)
        self.assertTrue(all(r['exit_code']==0 for r in state['executions']))
        self.assertEqual(sum(r['poses'] for r in state['product_results']),950)
        candidates={a['candidate_index'] for p in state['products'] for a in p['aliases']}
        self.assertEqual(candidates,{6,12,15,21,28,29,30,32,39,41,42,44,48,52,53,55})
        for relative,h in state['input_sha256'].items():
            self.assertEqual(hashlib.sha256((ROOT/relative).read_bytes()).hexdigest(),h)
        for relative,h in state['output_sha256'].items():
            self.assertEqual(hashlib.sha256((self.folder/relative).read_bytes()).hexdigest(),h)

    def test_per_seed_scores_and_counts_match_all_pose_metrics(self):
        for result in self.state['product_results']:
            with (self.folder/result['product_id']/'pose_metrics.csv').open() as h:rows=list(csv.DictReader(h))
            self.assertEqual(len(rows),50)
            for seed in result['seed_results']:
                group=[r for r in rows if int(r['seed'])==seed['seed']]
                self.assertEqual(len(group),10)
                valid=[r for r in group if r['chemistry_geometry_valid']=='True']
                self.assertEqual(len(valid),seed['chemistry_geometry_valid_poses'])
                if valid:self.assertEqual(min(float(r['docking_score_kcal_mol']) for r in valid),seed['best_score_kcal_mol'])

    def test_cross_seed_consensus_is_reproducible_from_saved_sdfs(self):
        for product in self.state['products']:
            context=context_for(product)
            poses=[]
            for path in (self.folder/product['product_id']/'poses').glob('seed_*_top5.sdf'):
                for mol in Chem.SDMolSupplier(str(path)):
                    self.assertIsNotNone(mol)
                    poses.append((int(mol.GetProp('seed')),int(mol.GetProp('within_seed_distinct_rank')),
                                  float(mol.GetProp('docking_score_kcal_mol')),mol.GetConformer().GetPositions(),
                                  int(mol.GetProp('pose_index'))))
            rep=min(poses,key=lambda p:(p[2],p[0],p[4]))
            members=[p for p in poses if symmetry_rmsd(p[3],rep[3],context['permutations'],context['ligand_indices'])<2.0]
            result=next(r for r in self.state['product_results'] if r['product_id']==product['product_id'])
            self.assertEqual(len({p[0] for p in members}),result['clusters'][0]['seed_support_top5'])
            self.assertEqual(len({p[0] for p in members if p[1]==1}),result['clusters'][0]['seed_support_top1'])


if __name__=='__main__':unittest.main()
