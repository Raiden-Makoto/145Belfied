"""Ensemble pooling, split-panel support and per-job search budgets."""
import sys
import unittest
from pathlib import Path
import numpy as np

ROOT=Path(__file__).resolve().parents[1];sys.path.insert(0,str(ROOT/'scripts/docking'))
from report_ensemble_docking import belongs,top_by_seed,support,classify_panel_support
from dock_candidates import launch_command


class EnsembleDockingRules(unittest.TestCase):
    def setUp(self):
        self.context={'permutations':np.asarray([[0]]),'ligand_indices':np.asarray([0])}

    def record(self,member,seed,score,x,role='new_ensemble_member',index=1):
        return {'member_id':member,'seed':seed,'score':score,'pose_index':index,
                'xyz':np.asarray([[x,0.,0.]]),'role':role}

    def test_rank_all_members_before_distinct_pose_selection(self):
        records=[self.record('A_core_01',1,-8,0),self.record('B_core_02',1,-12,.2),
                 self.record('A_core_01',1,-10,5,index=2)]
        selected=top_by_seed(records,self.context,[1],2,5)
        self.assertEqual([(r['member_id'],r['rank']) for r in selected],[('B_core_02',1),('A_core_01',2)])

    def test_top_five_distinct_limit_does_not_truncate_before_clustering(self):
        records=[self.record('A_core_01',1,-20+i*.01,0,index=i+1) for i in range(10)]
        records += [self.record('B_core_02',1,-10+i,5*i,index=i+1) for i in range(1,7)]
        selected=top_by_seed(records,self.context,[1],2,5)
        self.assertEqual(len(selected),5)
        self.assertEqual(sum(r['member_id']=='B_core_02' for r in selected),4)

    def test_direct_reference_support_avoids_transitive_cluster_claims(self):
        records=[dict(self.record('A_core_01',s,-10,x),rank=1) for s,x in [(1,0.),(2,1.8),(3,3.6)]]
        self.assertEqual(support(records,np.asarray([[0.,0.,0.]]),self.context,2),{'top1':2,'top5':2})

    def test_split_panels_exclude_historical_controls(self):
        a=self.record('A__core_01',1,-10,0);b=self.record('B__core_02',1,-10,0)
        old=self.record('A__reference_control',1,-10,0,'historical_reference_control')
        self.assertTrue(belongs(a,'new_core_01'));self.assertFalse(belongs(b,'new_core_01'))
        self.assertFalse(belongs(old,'new_core_01'));self.assertTrue(belongs(old,'historical_only'))
        self.assertTrue(belongs(a,'combined'));self.assertFalse(belongs(a,'historical_only'))

    def test_pooled_agreement_cannot_replace_both_panel_support(self):
        self.assertEqual(classify_panel_support({'a':{'top1':5,'top5':5},'b':{'top1':0,'top5':3}},True),'geometry_or_sampling_sensitive')
        self.assertEqual(classify_panel_support({'a':{'top1':5,'top5':5},'b':{'top1':1,'top5':4}},True),'ranking_sensitive')
        self.assertEqual(classify_panel_support({'a':{'top1':5,'top5':5},'b':{'top1':4,'top5':4}},True),'finite_panel_agreement')
        self.assertEqual(classify_panel_support({'a':{'top1':5,'top5':5},'b':{'top1':5,'top5':5}},False),'pose_quality_issue')

    def test_command_respects_variable_budget_and_shared_search_limits(self):
        config={'reference_preparation':'tools/9BC2/redocking','search':{'runs_per_seed':8,'max_evaluations':2500000,
            'max_generations':42000,'population_size':150,'local_search_iterations':300,'heuristics':False,'autostop':False}}
        command=launch_command({'product_id':'a','input_dir':'input'},607,ROOT/'output',config)
        self.assertEqual(command[command.index('--nrun')+1],'8')
        self.assertEqual(command[command.index('--seed')+1],'607,1607,2607')
        self.assertEqual(command[command.index('--nev')+1],'2500000')
        self.assertEqual(command[command.index('--autostop')+1],'0')


if __name__=='__main__':unittest.main()
