"""Chemical assignment symmetry, local core geometry and balanced sampling controls."""
import itertools
import json
import sys
import unittest
from pathlib import Path

import numpy as np

ROOT=Path(__file__).resolve().parents[1]
sys.path.insert(0,str(ROOT/'scripts/docking'))
from prepare_ligand_ensemble import amide_model,canonical_bits,fixed_core,core_rmsd,allocate_budget
from report_shortlist_followup import comparison_context
from dock_candidates import context_for


class LigandEnsembleRules(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.source=json.loads((ROOT/'runs/2026-12-12_03-20-53.983620Z/docking_followup/2026-12-18_04-29-53.507005Z/followup.json').read_text())

    def test_joint_symmetry_not_independent_branch_flips(self):
        for product in self.source['source_products']:
            context=comparison_context(context_for(product));model=amide_model(context)
            expected=4 if product['product_id'].startswith('candidate_053_') else 2
            self.assertEqual(len(model['assignments']),expected)
            self.assertEqual(len(model['assignments'])*len(model['masks']),2**len(model['variable_spec_indices']))
            for bits in itertools.product((0,1),repeat=len(model['variable_spec_indices'])):
                for mask in model['masks']:
                    self.assertEqual(canonical_bits(bits,model),canonical_bits(tuple(b^m for b,m in zip(bits,mask)),model))

    def test_core_comparison_ignores_global_rotation_and_translation(self):
        context=comparison_context(context_for(self.source['source_products'][0]));core=fixed_core(context,amide_model(context))
        xyz=context['initial'];rot=np.asarray([[0.,-1.,0.],[1.,0.,0.],[0.,0.,1.]])
        self.assertAlmostEqual(core_rmsd(xyz,xyz@rot+np.asarray([20.,-5.,8.]),core),0.,places=6)
        distorted=xyz.copy();distorted[core['atom_indices'][0]]+=np.asarray([3.,0.,0.])
        self.assertGreater(core_rmsd(xyz,distorted,core),.15)

    def test_core_excludes_cage_interior_and_retains_amide_planes(self):
        context=comparison_context(context_for(self.source['source_products'][0]));model=amide_model(context);core=fixed_core(context,model)
        ring_atoms={i for ring in core['rings'] for i in ring}
        self.assertTrue(ring_atoms<=set(core['atom_indices']))
        self.assertTrue(all(len(r) in (5,6) for r in core['rings']))
        for spec in model['specs']:
            if spec['indices'][2] in ring_atoms:self.assertIn(spec['oxygen'],core['atom_indices'])

    def test_budget_is_equal_by_assignment_not_number_of_conformers(self):
        members=[{'member_id':f'A{i}','assignment_id':'A'} for i in range(3)]
        members+=[{'member_id':'B0','assignment_id':'B'}]
        for offset in range(5):
            allocation=allocate_budget(members,100,offset)
            self.assertEqual(sum(allocation.values()),100)
            self.assertEqual(sum(v for k,v in allocation.items() if k.startswith('A')),50)
            self.assertEqual(allocation['B0'],50)
            self.assertLessEqual(max(allocation[k] for k in ('A0','A1','A2'))-min(allocation[k] for k in ('A0','A1','A2')),1)


if __name__=='__main__':unittest.main()
