"""Integrity, pose-export fidelity, and DuckDB cross-check tests for Deliverable #1."""
import csv
import io
import json
import subprocess
import sys
import unittest
from pathlib import Path
import numpy as np
from rdkit import Chem

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / 'scripts/docking'))
from dock_candidates import sha, verify_hashes

RUN = ROOT / 'runs/2026-12-12_03-20-53.983620Z/deliverable/2026-12-19_04-41-20.061137Z'


class DeliverableOutputs(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.manifest = json.loads((RUN / 'deliverable.json').read_text())
        cls.pointer = json.loads((ROOT / 'runs/active_deliverable.json').read_text())
        cls.candidates = list(csv.DictReader(io.StringIO((RUN / 'deliverable_candidates.csv').read_text())))
        cls.leads = list(csv.DictReader(io.StringIO((RUN / 'deliverable_leads.csv').read_text())))

    def test_pointer_and_all_input_output_hashes(self):
        self.assertEqual(self.pointer['manifest'], str((RUN / 'deliverable.json').relative_to(ROOT)))
        self.assertEqual(self.pointer['manifest_sha256'], sha(RUN / 'deliverable.json'))
        verify_hashes(self.manifest['input_sha256'])
        verify_hashes({str((RUN / p).relative_to(ROOT)): h for p, h in self.manifest['output_sha256'].items()})
        self.assertFalse(self.manifest['new_docking_performed'])
        self.assertFalse(self.manifest['new_refinement_performed'])

    def test_candidate_and_lead_counts_and_source_consistency(self):
        self.assertEqual(len(self.candidates), 8)
        self.assertEqual(len({r['product_id'] for r in self.candidates}), 6)
        self.assertEqual(len(self.leads), 3)
        self.assertEqual({int(r['candidate_index']) for r in self.leads}, {6, 39, 53})
        self.assertEqual({r['product_id'] for r in self.leads}, {'candidate_006_site_01_stereo_01', 'candidate_053_site_01_stereo_01'})
        smi_lines = (RUN / 'deliverable_leads.smi').read_text().splitlines()
        self.assertEqual(smi_lines, [r['canonical_smiles'] for r in self.leads])

        p6_rows = [r for r in self.leads if r['product_id'] == 'candidate_006_site_01_stereo_01']
        self.assertEqual(len(p6_rows), 2)
        self.assertEqual({r['is_saturated_alias'] for r in p6_rows}, {'FALSE', 'TRUE'})
        p6_ana = json.loads((ROOT / self.manifest['source_runs']['paired_6_run'] / 'analysis.json').read_text())
        p53_ana = json.loads((ROOT / self.manifest['source_runs']['paired_53_run'] / 'analysis.json').read_text())
        for r in p6_rows:
            self.assertEqual(r['glu329_clean_top1'], '5/5 / 5/5 / 4/5')
            self.assertEqual(r['his335_clean_top1'], '5/5 / 5/5 / 5/5')
            self.assertAlmostEqual(float(r['paired_penalty_delta_median_kcal_mol']), round(p6_ana['paired_penalty_delta_kcal_mol']['median'], 4), places=4)
            self.assertIn('5101', r['ranking_exceptions'])

        p53 = next(r for r in self.leads if r['product_id'] == 'candidate_053_site_01_stereo_01')
        self.assertEqual(p53['glu329_clean_top1'], '5/5 / 5/5 / 5/5')
        self.assertEqual(p53['his335_clean_top1'], '5/5 / 5/5 / 5/5')
        self.assertAlmostEqual(float(p53['paired_penalty_delta_median_kcal_mol']), round(p53_ana['paired_penalty_delta_kcal_mol']['median'], 4), places=4)
        self.assertEqual(p53['ranking_exceptions'], 'None')

    def test_exported_lead_pose_sdfs_match_source_baseline_winners(self):
        checks = [
            (
                'poses/priority1_6_39_stereo01_core02_refined_baseline_leader.sdf',
                ROOT / self.manifest['source_runs']['paired_6_run'] / 'poses/baseline__refined_top5.sdf',
            ),
            (
                'poses/priority2_53_stereo01_core01_refined_baseline_leader.sdf',
                ROOT / self.manifest['source_runs']['paired_53_run'] / 'poses/baseline__refined_top5.sdf',
            ),
        ]
        for rel, src_path in checks:
            exported = Chem.SDMolSupplier(str(RUN / rel))[0]
            self.assertIsNotNone(exported)
            seed = exported.GetProp('seed')
            pose_idx = exported.GetProp('pose_index')
            src = next(
                m for m in Chem.SDMolSupplier(str(src_path))
                if m.GetProp('rank') == '1' and m.GetProp('seed') == seed and m.GetProp('pose_index') == pose_idx
            )
            np.testing.assert_allclose(exported.GetConformer().GetPositions(), src.GetConformer().GetPositions(), atol=1e-4)

    def test_duckdb_portfolio_candidates_matches_csv(self):
        query = (
            'con <- DBI::dbConnect(duckdb::duckdb(shared_home = FALSE), dbdir = "celiac.duckdb", read_only = TRUE); '
            'on.exit(DBI::dbDisconnect(con, shutdown = TRUE)); '
            'df <- DBI::dbGetQuery(con, "SELECT deliverable_id, priority, product_id, candidate_index, parent_molecule_chembl_id, glu329_clean_top1, his335_clean_top1 FROM portfolio_candidates ORDER BY priority NULLS LAST, product_id, candidate_index"); '
            'cat(jsonlite::toJSON(df, auto_unbox = TRUE, na = "string"))'
        )
        proc = subprocess.run(['Rscript', '-e', query], cwd=ROOT, capture_output=True, text=True, check=True)
        db_rows = json.loads(proc.stdout)
        self.assertEqual(len(db_rows), len(self.candidates))
        for db_r, csv_r in zip(db_rows, self.candidates):
            self.assertEqual(db_r['product_id'], csv_r['product_id'])
            self.assertEqual(int(db_r['candidate_index']), int(csv_r['candidate_index']))
            self.assertEqual(db_r['parent_molecule_chembl_id'], csv_r['parent_molecule_chembl_id'])
            if csv_r['glu329_clean_top1']:
                self.assertEqual(db_r['glu329_clean_top1'], csv_r['glu329_clean_top1'])
                self.assertEqual(db_r['his335_clean_top1'], csv_r['his335_clean_top1'])


if __name__ == '__main__':
    unittest.main()
