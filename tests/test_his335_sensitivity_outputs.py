"""Receptor invariants, matrix completeness, hash integrity, and numerical replay for His335 sensitivity."""
import csv
import io
import json
import sys
import unittest
from collections import Counter
from pathlib import Path
import numpy as np
from rdkit import Chem

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / 'scripts/docking'))
from dock_candidates import verify_hashes, sha, context_for, receptor_data, grid_box
from analyze_protonation import fingerprint
from analyze_ranking import read_atoms
from report_ensemble_docking import load_product
from report_shortlist_followup import comparison_context
from audit_strain_contacts import TERMS, canonical_pose, relax
from prepare_ligand_ensemble import amide_model

RUN = ROOT / 'runs/2026-12-12_03-20-53.983620Z/protonation_sensitivity/2026-12-19_03-32-24.922674Z'


class His335Outputs(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.state = json.loads((RUN / 'experiment.json').read_text())
        cls.analysis = json.loads((RUN / 'analysis.json').read_text())

    def test_receptor_invariants_and_exact_typing(self):
        base = ROOT / 'tools/9BC2/redocking/receptor_rigid.pdbqt'
        base_atoms = read_atoms(base)
        base_fp = fingerprint(base_atoms)
        base_heavy = {a['name']: np.asarray(a['xyz']) for a in base_atoms if a['residue'].replace(' ', '') == 'A335' and a['type'] != 'HD'}
        expected_charges = {'HIP': 1, 'HID': 0, 'HIE': 0}
        for v in self.state['variants']:
            st = v['variant_id']
            self.assertEqual(v['audit']['formal_charge'], expected_charges[st])
            atoms = read_atoms(ROOT / v['preparation_dir'] / 'receptor_rigid.pdbqt')
            self.assertEqual(fingerprint(atoms), base_fp)
            heavy = {a['name']: np.asarray(a['xyz']) for a in atoms if a['residue'].replace(' ', '') == 'A335' and a['type'] != 'HD'}
            self.assertEqual(max(float(np.linalg.norm(heavy[k] - base_heavy[k])) for k in base_heavy), 0.0)
            types = {a['name']: a['type'] for a in atoms if a['residue'].replace(' ', '') == 'A335'}
            if st == 'HIP':
                self.assertEqual((types['ND1'], types['NE2']), ('N', 'N'))
                self.assertIn('HD1', types); self.assertIn('HE2', types)
            elif st == 'HID':
                self.assertEqual((types['ND1'], types['NE2']), ('N', 'NA'))
                self.assertIn('HD1', types); self.assertNotIn('HE2', types)
            else:
                self.assertEqual((types['ND1'], types['NE2']), ('NA', 'N'))
                self.assertNotIn('HD1', types); self.assertIn('HE2', types)

    def test_completed_matrix_on_gpu_and_native_benchmark_intact(self):
        s = self.state
        self.assertEqual(s['status'], 'complete')
        self.assertEqual(len(s['executions']), 45)
        self.assertEqual(len({e['job_id'] for e in s['executions']}), 45)
        self.assertEqual(s['executed_searches'], 2250)
        self.assertTrue(all(v['native_status'] == 'passed' for v in s['variants']))
        self.assertEqual(Counter(e['role'] for e in s['executions']), {'native_reference_control': 15, 'protonation_lead': 30})
        for e in s['executions']:
            self.assertEqual(e['exit_code'], 0)
            self.assertEqual(e['runs'], 50)
            self.assertIn('--nrun 50', e['command'])
            self.assertIn('--nev 2500000', e['command'])
            self.assertIn('--autostop 0', e['command'])
            self.assertNotIn('--loadxml', e['command'])
            self.assertNotIn('--lsref', e['command'])
            log = RUN / 'variants' / e['variant_id'] / e['member_id'] / 'raw' / f"seed_{e['seed']}.log"
            self.assertIn('Apple M3 Pro', log.read_text())
        native = ROOT / 'tools/9BC2/validation/2026-12-18_01-01-17.165669Z/benchmark.json'
        self.assertEqual(sha(native), '2d82863112866163c0d593de4c9b5f4d57394ad3ac75de57058e04efbab2b98d')

    def test_all_input_raw_analysis_and_output_hashes(self):
        verify_hashes(self.state['input_sha256'])
        for e in self.state['executions']:
            verify_hashes({str((RUN / p).relative_to(ROOT)): h for p, h in e['raw_sha256'].items()})
        verify_hashes(self.analysis['input_sha256'])
        verify_hashes({str((RUN / p).relative_to(ROOT)): h for p, h in self.state['output_sha256'].items()})
        self.assertEqual(self.analysis['source_manifest_input_sha256'], self.state['input_sha256'])

    def test_full_pose_scope_mmff_closure_and_paired_state_deltas(self):
        self.assertEqual(self.analysis['candidate_poses'], 1500)
        self.assertEqual(self.analysis['valid_candidate_poses'], 1500)
        self.assertEqual(self.analysis['no_severe_overlap_candidate_poses'], 1500)
        self.assertEqual(self.analysis['winner_exceptions'], [])
        rows = list(csv.DictReader(io.StringIO((RUN / 'pose_metrics.csv').read_text())))
        self.assertEqual(len(rows), 1500)
        self.assertEqual(set(Counter((r['state'], r['lead_id'], r['seed']) for r in rows).values()), {50})
        ref_by_lead = {l['lead_id']: l['reference_energy_kcal_mol'] for l in self.state['leads']}
        energies = list(csv.DictReader(io.StringIO((RUN / 'post_docking_strain.csv').read_text())))
        for row in energies:
            self.assertEqual(row['strain_status'], 'complete')
            e = json.loads(row['H_optimized_MMFF_energy_kcal_mol'])
            self.assertAlmostEqual(e['total'], sum(e[t] for t in TERMS), places=5)
            self.assertAlmostEqual(float(row['reference_penalty_kcal_mol']), e['total'] - ref_by_lead[row['lead_id']], places=6)
        winners = {}
        for row in csv.DictReader(io.StringIO((RUN / 'seed_winners.csv').read_text())):
            winners[(row['lead_id'], row['state'], int(row['seed']))] = json.loads(row['winner'])
        paired = list(csv.DictReader(io.StringIO((RUN / 'paired_state_comparison.csv').read_text())))
        self.assertEqual(len(paired), 20)
        for r in paired:
            lid, st, seed = r['lead_id'], r['state'], int(r['seed'])
            w_base = winners[(lid, 'HIP', seed)]
            w_alt = winners[(lid, st, seed)]
            self.assertAlmostEqual(float(r['score_delta_alt_minus_HIP_kcal_mol']), w_alt['docking_score_kcal_mol'] - w_base['docking_score_kcal_mol'], places=6)
            self.assertAlmostEqual(float(r['penalty_delta_alt_minus_HIP_kcal_mol']), w_alt['reference_penalty_kcal_mol'] - w_base['reference_penalty_kcal_mol'], places=6)

    def test_numerical_replay_both_leads_under_hid(self):
        rows = list(csv.DictReader(io.StringIO((RUN / 'post_docking_strain.csv').read_text())))
        prep = ROOT / next(v['preparation_dir'] for v in self.state['variants'] if v['variant_id'] == 'HID')
        rdata, gbox = receptor_data(prep), grid_box(prep)
        for lead in self.state['leads']:
            lid = lead['lead_id']
            prod = lead['source_product']
            ctx = comparison_context(context_for(prod))
            mol = next(m for m in Chem.SDMolSupplier(str(RUN / f'poses/HID__{lid}_top5.sdf')) if m.GetProp('rank') == '1')
            seed = int(mol.GetProp('seed'))
            plan = [{'canonical_product_id': prod['product_id'], 'member_id': lid, 'seed': seed, 'runs': 50}]
            records, _, _ = load_product(
                RUN / 'variants/HID',
                {'configuration': self.state['configuration'], 'plan': plan},
                {'members': [{**lead, 'canonical_product_id': prod['product_id']}]},
                prod, ctx, rdata, gbox,
            )
            record = next(r for r in records if r['pose_index'] == int(mol.GetProp('pose_index')))
            original = record['xyz']
            np.testing.assert_allclose(mol.GetConformer().GetPositions(), original, atol=0.000051)
            audit = json.loads((ROOT / lead['source_strain_audit'] / 'audit.json').read_text())
            optimized, check = relax(
                canonical_pose(ctx, original), ctx, amide_model(ctx), tuple(int(v) for v in lead['expected_orbit']), audit['configuration'], 'hydrogens_only'
            )
            np.testing.assert_allclose(Chem.RemoveHs(optimized).GetConformer().GetPositions(), original, atol=1e-10)
            row = next(r for r in rows if r['state'] == 'HID' and r['lead_id'] == lid and r['seed'] == str(seed) and r['pose_index'] == mol.GetProp('pose_index'))
            self.assertAlmostEqual(check['energy_kcal_mol']['total'], json.loads(row['H_optimized_MMFF_energy_kcal_mol'])['total'], delta=1e-5)


if __name__ == '__main__':
    unittest.main()
