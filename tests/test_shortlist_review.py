"""Evidence-preserving prioritization, unequal budgets and source-specific energies."""
import csv,io,json,sys,unittest
from pathlib import Path
from statistics import median
ROOT=Path(__file__).resolve().parents[1];sys.path.insert(0,str(ROOT/'scripts/docking'))
from dock_candidates import sha,verify_hashes
from review_shortlist import P6,P53
RUN=ROOT/'runs/2026-12-12_03-20-53.983620Z/shortlist_review/2026-12-18_22-42-01.772343Z'

class ShortlistReview(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.review=json.loads((RUN/'review.json').read_text());cls.data=json.loads((RUN/'shortlist.json').read_text())
        cls.sources=cls.data['source_runs'];cls.items={r['product_id']:r for r in cls.data['shortlist']}

    def test_provenance_all_sources_outputs_and_current_pointer(self):
        verify_hashes(self.review['input_sha256']);verify_hashes(self.data['source_sha256'])
        verify_hashes({str((RUN/p).relative_to(ROOT)):h for p,h in self.review['output_sha256'].items()})
        pointer=json.loads((ROOT/'runs/active_shortlist.json').read_text())
        if pointer['review']==str((RUN/'review.json').relative_to(ROOT)):
            self.assertEqual(pointer['review_sha256'],sha(RUN/'review.json'));self.assertEqual(pointer['shortlist_sha256'],sha(RUN/'shortlist.json'))
        else:
            self.assertEqual(pointer['previous_review'],str((RUN/'review.json').relative_to(ROOT)))
            active_review=json.loads((ROOT/pointer['review']).read_text());verify_hashes(active_review['input_sha256'])
            self.assertEqual(pointer['review_sha256'],sha(ROOT/pointer['review']))
            self.assertEqual(pointer['shortlist_sha256'],sha(ROOT/pointer['shortlist']))
        for item in self.items.values():
            for file in item.get('recovered_pose_files',[]):self.assertIn(file,self.data['source_sha256'])

    def test_all_six_products_retained_aliases_not_extra_hits(self):
        self.assertEqual(len(self.items),6);self.assertEqual(self.data['prioritized_unique_products'],2)
        self.assertEqual({a['candidate_index'] for a in self.items[P6]['aliases']},{6,39})
        self.assertEqual(self.items[P6]['priority'],1);self.assertEqual(self.items[P53]['priority'],2)
        self.assertEqual(sum(r['priority'] is None for r in self.items.values()),4)
        initial_path=next(p for p in self.data['source_sha256'] if p.endswith('/inspection/2026-12-18_02-55-20.144985Z/shortlist.json'))
        initial=json.loads((ROOT/initial_path).read_text())
        self.assertEqual(set(self.items),{r['product_id'] for r in initial['shortlist']})
        self.assertEqual(set(self.items)|set(self.data['other_catalog_products']['product_ids']),{r['product_id'] for r in initial['all_product_recommendations']})

    def test_recovery_not_overstated_and_unequal_search_budgets_explicit(self):
        rows=self.data['comparison_rows'];self.assertEqual(len(rows),12)
        self.assertEqual([r['top1_family_seeds'] for r in rows if r['panel']=='core_02_refined'],[5,5,4])
        self.assertEqual([r['clean_family_and_Gln276_top1_seeds'] for r in rows if r['panel']=='core_02_refined'],[5,5,4])
        self.assertTrue(all(r['top5_family_seeds']==5 for r in rows))
        self.assertTrue(all(r['top1_family_seeds']==5 for r in rows if r['product_id']==P53))
        for row in rows:self.assertEqual(row['runs_per_seed'],50 if row['product_id']==P6 else 20)
        six_seeds=next(r['seeds'] for r in rows if r['product_id']==P6);other=next(r['seeds'] for r in rows if r['product_id']==P53)
        self.assertFalse(set(six_seeds)&set(other));self.assertTrue(all(r['winner_count']==5 for r in rows))
        ensemble=json.loads((ROOT/self.sources['ensemble_run']/'analysis.json').read_text())
        result=next(r for r in ensemble['results'] if r['product_id']==P53)
        self.assertTrue(all(v['top1']==5 for v in result['shared_new_leader_panel_support'].values()))

    def test_contact_and_penalty_numbers_recomputed_from_source_winners(self):
        paired=list(csv.DictReader(io.StringIO((ROOT/self.sources['paired_run']/'seed_winners.csv').read_text())))
        audit=json.loads((ROOT/self.sources['strain_run']/'audit.json').read_text())
        strain=json.loads((ROOT/self.sources['strain_run']/'report.json').read_text())
        for row in self.data['comparison_rows']:
            if row['product_id']==P6:
                member='unrefined' if row['panel'].endswith('_unrefined') else 'refined'
                own=[json.loads(r['winner']) for r in paired if r['variant_id']==row['variant_id'] and r['member_id']==member]
                energy=[r['reference_penalty_kcal_mol'] for r in own];profiles=[r['profile'] for r in own]
                self.assertEqual(row['Gln276_top1_seeds'],sum(r['Gln276_contact'] for r in own))
            else:
                own=[r for r in audit['records'] if r['product_id']==P53 and r['panel']==row['panel'] and r['variant_id']==row['variant_id']]
                reference=strain['reference_minima'][P53]['energy_kcal_mol']['total']
                energy=[r['relaxations']['hydrogens_only']['energy_kcal_mol']['total']-reference for r in own];profiles=[r['contacts'] for r in own]
                self.assertEqual(row['observed_N_O_hbond_winners'],0)
                self.assertIsNone(row['Gln276_top1_seeds'])
            self.assertEqual(row['penalty_kcal_mol'],{'minimum':min(energy),'median':median(energy),'maximum':max(energy)})
            self.assertEqual(row['rebuilt_contact_winners'],sum(bool(p['template_repaired_contact_atoms']) for p in profiles))
            self.assertEqual(row['modified_observed_contact_winners'],sum(bool(p['modified_observed_contact_atoms']) for p in profiles))
            self.assertEqual(row['severe_overlap_winners'],0)
        primary=[r for r in self.data['comparison_rows'] if r['product_id']==P53 and r['panel']=='core_01']
        control=[r for r in self.data['comparison_rows'] if r['product_id']==P53 and r['panel']=='core_02']
        self.assertLess(max(r['penalty_kcal_mol']['maximum'] for r in primary),min(r['penalty_kcal_mol']['minimum'] for r in control))

    def test_repaired_tip_ranking_exception_is_preserved(self):
        exceptions=self.data['ranking_exceptions'];self.assertEqual(len(exceptions),1)
        e=exceptions[0];self.assertEqual((e['variant_id'],e['seed']),('mp0',5101))
        self.assertEqual(e['winner']['profile']['template_repaired_contact_atoms'],['A329:CD','A329:OE2'])
        self.assertFalse(e['winner']['Gln276_contact']);self.assertTrue(e['best_target_family_pose']['Gln276_contact'])
        self.assertAlmostEqual(e['best_target_family_pose']['docking_score_kcal_mol']-e['winner']['docking_score_kcal_mol'],.06)
        self.assertGreater(e['winner']['reference_penalty_kcal_mol'],32.)
        self.assertEqual(sum(r['rebuilt_contact_winners'] for r in self.data['comparison_rows']),1)
        self.assertFalse(self.data['new_docking_performed']);self.assertFalse(self.data['new_refinement_performed'])
        self.assertIn('without a hydrogen-bond target',self.data['next_step'])

if __name__=='__main__':unittest.main()
