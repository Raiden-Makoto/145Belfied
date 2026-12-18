"""Selection, consensus metrics, and geometry guards for the exploratory runner."""
import json
import sys
import unittest
from pathlib import Path

import numpy as np

ROOT=Path(__file__).resolve().parents[1]
sys.path.insert(0,str(ROOT/'scripts/docking'))
from dock_candidates import selected_products, context_for, cluster_poses, geometry_checks, launch_command


class CandidateDockingChecks(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        review=ROOT/'runs/2026-12-12_03-20-53.983620Z/docking_readiness/adducts/2026-12-18_02-01-20.116738Z/reviews/2026-12-18_02-19-32.377243Z/summary.json'
        cls.review=json.loads(review.read_text())
        cls.products=selected_products(cls.review,ROOT/cls.review['preparation'])

    def test_only_reviewed_pilot_is_selected_with_aliases_preserved(self):
        self.assertEqual(len(self.products),19)
        aliases=[a for p in self.products for a in p['aliases']]
        self.assertEqual(len(aliases),21)
        self.assertEqual({a['candidate_index'] for a in aliases},set(self.review['pilot_candidate_ids']))
        shared=[p for p in self.products if len(p['aliases'])>1]
        self.assertEqual(len(shared),2)
        self.assertTrue(all({a['candidate_index'] for a in p['aliases']}=={6,39} for p in shared))

    def test_selection_rejects_inconsistent_review(self):
        changed=json.loads(json.dumps(self.review));changed['pilot_candidate_ids'].append(5)
        with self.assertRaises(ValueError):selected_products(changed,ROOT/changed['preparation'])

    def test_clustering_measures_fixed_frame_agreement_not_superposed_shape(self):
        context={'permutations':np.asarray([[0,1]]),'ligand_indices':np.asarray([0,1])}
        start=np.asarray([[0.,0.,0.],[1.,0.,0.]])
        rows=[{'xyz':start,'score':-5.,'seed':11,'pose_index':1},
              {'xyz':start+.1,'score':-4.,'seed':23,'pose_index':1},
              {'xyz':start+4.,'score':-3.,'seed':37,'pose_index':1}]
        self.assertEqual(cluster_poses(rows,context,2.),[0,2])
        self.assertEqual([r['cluster'] for r in rows],[1,1,2])

    def test_anchor_and_covalent_geometry_changes_are_detected(self):
        context=context_for(self.products[0]);xyz=context['initial'].copy()
        settings={'max_anchor_movement_angstrom':.01,'max_covalent_bond_change_angstrom':.03,
                  'max_rigid_amide_change_degrees':1.,'severe_vdw_overlap_angstrom':1.}
        receptor={'xyz':np.asarray([[100.,100.,100.]]),'radii':np.asarray([1.7]),'residues':['A999']}
        box=(np.repeat(-1000.,3),np.repeat(1000.,3))
        conf=context['molecule'].GetConformer()
        issues,checks=geometry_checks(context,xyz,settings,receptor,box,conf)
        self.assertEqual(issues,[])
        self.assertTrue(checks['no_severe_overlap'])
        xyz[context['n']]+=[1.,0.,0.]
        self.assertIn('anchor_moved',geometry_checks(context,xyz,settings,receptor,box,conf)[0])
        xyz=context['initial'].copy();xyz[context['sg']]+=[5.,0.,0.]
        self.assertIn('covalent_bond_changed',geometry_checks(context,xyz,settings,receptor,box,conf)[0])

    def test_launch_uses_independent_three_integer_seeds_and_declared_budget(self):
        search={'runs_per_seed':10,'max_evaluations':2500000,'max_generations':42000,
                'population_size':150,'local_search_iterations':300,'heuristics':False,'autostop':False}
        command=launch_command(self.products[0],23,ROOT/'runs/example',
                               {'reference_preparation':'tools/9BC2/redocking','search':search})
        self.assertEqual(command[command.index('--seed')+1],'23,1023,2023')
        self.assertEqual(command[command.index('--nrun')+1],'10')
        self.assertNotIn('--loadxml',command)
        self.assertIn('--flexres',command)


if __name__=='__main__':unittest.main()
