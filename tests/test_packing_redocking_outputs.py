"""Provenance, matched-input, and numerical replay checks for the 53 packing paired redocking run."""
import csv
import io
import json
import sys
import unittest
from collections import Counter
from pathlib import Path
import numpy as np
from rdkit import Chem
from meeko import PDBQTMolecule, RDKitMolCreate

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / 'scripts/docking'))
from dock_candidates import verify_hashes, sha, context_for, receptor_data, grid_box
from report_ensemble_docking import load_product
from report_shortlist_followup import comparison_context
from redock_refined_pair import match_frame
from audit_strain_contacts import TERMS, canonical_pose, relax, bits_for
from prepare_ligand_ensemble import amide_model

RUN = ROOT / 'runs/2026-12-12_03-20-53.983620Z/packing_redocking/2026-12-19_01-59-02.049796Z'


class PackingRedockingOutputs(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.state = json.loads((RUN / 'experiment.json').read_text())
        cls.context = comparison_context(context_for(cls.state['source_product']))
        cls.model = amide_model(cls.context)

    def test_prepared_pair_has_preserved_graph_frame_orbit_and_energy_separation(self):
        penalties = {}
        expected_orbit = tuple(int(v) for v in self.state['expected_orbit'])
        for member in self.state['members']:
            checks = member['checks']
            self.assertTrue(all(checks[k] for k in ('graph_stereo_roundtrip', 'all_amides_rigid', 'unique_tether')))
            self.assertNotIn('score_kcal_mol', checks['prepared_contact_profile'])
            self.assertEqual(checks['prepared_contact_profile']['severe_overlap_pairs_including_Cys277'], 0)
            self.assertEqual(tuple(checks['preserved_amide_orbit']), expected_orbit)
            self.assertLessEqual(checks['anchor_max_error_A'], 0.01)
            self.assertLessEqual(checks['covalent_bond_change_A'], 0.03)
            source = Chem.SDMolSupplier(str(ROOT / member['source_sdf']))[0].GetConformer().GetPositions()
            parsed = PDBQTMolecule.from_file(str(ROOT / member['input_dir'] / 'adduct_flex.pdbqt'))
            mol = Chem.RemoveHs(RDKitMolCreate.from_pdbqt_mol(parsed, keep_flexres=True)[0])
            _, xyz, error = match_frame(mol, self.context, source)
            self.assertLess(error, 0.01)
            self.assertAlmostEqual(error, checks['max_preparation_frame_error_A'])
            self.assertEqual(bits_for(Chem.RemoveHs(canonical_pose(self.context, xyz)), self.model), expected_orbit)
            if checks['rigid_frame_restoration'] is not None:
                self.assertLess(checks['rigid_frame_restoration']['internal_fit_max_error_A'], 0.001)
            energy = checks['H_optimized_prepared_MMFF_energy_kcal_mol']
            self.assertAlmostEqual(energy['total'], sum(energy[t] for t in TERMS), places=5)
            penalties[member['member_id']] = checks['sampled_reference_penalty_kcal_mol']
        self.assertGreater(penalties['unrefined'] - penalties['refined'], 7.0)

    def test_frame_restoration_preserves_pdbqt_fields_and_all_pair_distances(self):
        for member in self.state['members']:
            if member['checks']['rigid_frame_restoration'] is None:
                continue
            folder = ROOT / member['input_dir']
            before = (folder / 'raw/meeko_original_frame.pdbqt').read_text().splitlines()
            after = (folder / 'adduct_flex.pdbqt').read_text().splitlines()
            self.assertEqual(len(before), len(after))
            a, b = [], []
            for old, new in zip(before, after):
                if old.startswith(('ATOM  ', 'HETATM')):
                    self.assertEqual(old[:30] + old[54:], new[:30] + new[54:])
                    a.append([float(old[i:i + 8]) for i in (30, 38, 46)])
                    b.append([float(new[i:i + 8]) for i in (30, 38, 46)])
                else:
                    self.assertEqual(old, new)
            a = np.asarray(a)
            b = np.asarray(b)
            np.testing.assert_allclose(
                np.linalg.norm(a[:, None] - a[None, :], axis=2),
                np.linalg.norm(b[:, None] - b[None, :], axis=2),
                atol=0.002,
            )

    def test_pair_differs_only_in_coordinates_in_prepared_pdbqt(self):
        texts = [(ROOT / m['input_dir'] / 'adduct_flex.pdbqt').read_text().splitlines() for m in self.state['members']]

        def without_coordinates(line):
            return line[:30] + line[54:] if line.startswith(('ATOM  ', 'HETATM')) else line

        self.assertEqual(list(map(without_coordinates, texts[0])), list(map(without_coordinates, texts[1])))
        self.assertNotEqual(texts[0], texts[1])

    def test_completed_finite_matched_search_matrix(self):
        s = self.state
        self.assertIn(s['status'], ('complete', 'complete_with_quality_flags'))
        self.assertEqual(len(s['executions']), 45)
        self.assertEqual(len({e['job_id'] for e in s['executions']}), 45)
        self.assertEqual(s['executed_searches'], 2250)
        self.assertTrue(all(v['native_status'] == 'passed' for v in s['variants']))
        self.assertEqual(Counter(e['role'] for e in s['executions']), {'native_reference_control': 15, 'paired_candidate': 30})
        for e in s['executions']:
            self.assertEqual(e['exit_code'], 0)
            self.assertEqual(e['runs'], 50)
            self.assertIn('--nrun 50', e['command'])
            self.assertIn('--nev 2500000', e['command'])
            self.assertIn('--autostop 0', e['command'])
            log = RUN / 'variants' / e['variant_id'] / e['member_id'] / 'raw' / f"seed_{e['seed']}.log"
            self.assertIn('Apple M3 Pro', log.read_text())
            self.assertNotIn('--loadxml', e['command'])
            self.assertNotIn('--lsref', e['command'])
        self.assertEqual(len(set(s['configuration']['seeds'])), 5)
        for variant in s['variants']:
            for member in ('refined', 'unrefined', '9BC2_native_control'):
                self.assertEqual(
                    {e['seed'] for e in s['executions'] if e['variant_id'] == variant['variant_id'] and e['member_id'] == member},
                    set(s['configuration']['seeds']),
                )
        native = ROOT / 'tools/9BC2/validation/2026-12-18_01-01-17.165669Z/benchmark.json'
        self.assertEqual(sha(native), '2d82863112866163c0d593de4c9b5f4d57394ad3ac75de57058e04efbab2b98d')

    def test_all_input_raw_analysis_and_output_hashes(self):
        verify_hashes(self.state['input_sha256'])
        for e in self.state['executions']:
            verify_hashes({str((RUN / p).relative_to(ROOT)): h for p, h in e['raw_sha256'].items()})
        report = json.loads((RUN / 'analysis.json').read_text())
        verify_hashes(report['input_sha256'])
        verify_hashes({str((RUN / p).relative_to(ROOT)): h for p, h in self.state['output_sha256'].items()})
        self.assertEqual(report['source_manifest_input_sha256'], self.state['input_sha256'])

    def test_full_pose_scope_sensitivity_references_and_paired_strain_accounting(self):
        report = json.loads((RUN / 'analysis.json').read_text())
        self.assertEqual(report['candidate_poses'], 1500)
        self.assertEqual(report['valid_candidate_poses'], 1500)
        self.assertEqual(report['no_severe_overlap_candidate_poses'], 1500)
        self.assertEqual(report['reference_names'], ['target_refined', 'unrefined_control', 'core01', 'shared_pooled'])
        self.assertAlmostEqual(self.state['reference_energy_kcal_mol'], 88.05510735267008, places=10)
        rows = list(csv.DictReader(io.StringIO((RUN / 'pose_metrics.csv').read_text())))
        self.assertEqual(len(rows), 1500)
        self.assertEqual(set(Counter((r['variant_id'], r['member_id'], r['seed']) for r in rows).values()), {50})
        energies = list(csv.DictReader(io.StringIO((RUN / 'post_docking_strain.csv').read_text())))
        self.assertGreaterEqual(len(energies), 30)
        for row in energies:
            self.assertEqual(row['strain_status'], 'complete')
            energy = json.loads(row['H_optimized_MMFF_energy_kcal_mol'])
            self.assertAlmostEqual(energy['total'], sum(energy[t] for t in TERMS), places=5)
            self.assertAlmostEqual(float(row['reference_penalty_kcal_mol']), energy['total'] - self.state['reference_energy_kcal_mol'], places=6)
        paired = list(csv.DictReader(io.StringIO((RUN / 'paired_seed_comparison.csv').read_text())))
        self.assertEqual(len(paired), 15)
        for r in paired:
            self.assertAlmostEqual(
                float(r['paired_penalty_delta_refined_minus_control_kcal_mol']),
                float(r['refined_reference_penalty_kcal_mol']) - float(r['unrefined_reference_penalty_kcal_mol']),
                places=6,
            )

    def test_one_docked_winner_intrinsic_energy_numerical_replay(self):
        mol = next(m for m in Chem.SDMolSupplier(str(RUN / 'poses/baseline__refined_top5.sdf')) if m.GetProp('rank') == '1')
        audit = json.loads((ROOT / self.state['source_strain_audit'] / 'audit.json').read_text())
        expected = tuple(int(v) for v in self.state['expected_orbit'])
        seed = int(mol.GetProp('seed'))
        prep = ROOT / self.state['variants'][0]['preparation_dir']
        plan = [{'canonical_product_id': self.state['source_product']['product_id'], 'member_id': 'refined', 'seed': seed, 'runs': 50}]
        records, _, _ = load_product(
            RUN / 'variants/baseline',
            {'configuration': self.state['configuration'], 'plan': plan},
            {'members': self.state['members']},
            self.state['source_product'],
            self.context,
            receptor_data(prep),
            grid_box(prep),
        )
        record = next(r for r in records if r['pose_index'] == int(mol.GetProp('pose_index')))
        original = record['xyz']
        np.testing.assert_allclose(mol.GetConformer().GetPositions(), original, atol=0.000051)
        optimized, check = relax(canonical_pose(self.context, original), self.context, self.model, expected, audit['configuration'], 'hydrogens_only')
        np.testing.assert_allclose(Chem.RemoveHs(optimized).GetConformer().GetPositions(), original, atol=1e-10)
        rows = list(csv.DictReader(io.StringIO((RUN / 'post_docking_strain.csv').read_text())))
        row = next(
            r for r in rows
            if r['variant_id'] == 'baseline' and r['member_id'] == 'refined' and r['seed'] == mol.GetProp('seed') and r['pose_index'] == mol.GetProp('pose_index')
        )
        self.assertAlmostEqual(check['energy_kcal_mol']['total'], json.loads(row['H_optimized_MMFF_energy_kcal_mol'])['total'], delta=1e-5)


if __name__ == '__main__':
    unittest.main()
