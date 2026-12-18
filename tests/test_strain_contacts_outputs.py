"""Complete audit scope, numerical replay, provenance and observed-contact evidence."""
import csv
import json
import sys
import unittest
from collections import Counter
from pathlib import Path
from rdkit import Chem
ROOT=Path(__file__).resolve().parents[1];sys.path.insert(0,str(ROOT/'scripts/docking'))
from dock_candidates import verify_hashes,sha,context_for
from prepare_candidate_adducts import plain_smiles
from prepare_ligand_ensemble import amide_model
from report_shortlist_followup import comparison_context
from audit_strain_contacts import relax,canonical_pose,TERMS


class StrainContactOutputs(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.output_dir=ROOT/'runs/2026-12-12_03-20-53.983620Z/strain_contacts/2026-12-18_20-14-47.261806Z'
        cls.audit=json.loads((cls.output_dir/'audit.json').read_text());cls.report=json.loads((cls.output_dir/'report.json').read_text())
        cls.source=ROOT/cls.audit['configuration']['source_run'];cls.source_state=json.loads((cls.source/'experiment.json').read_text())
        ensemble=json.loads((ROOT/cls.source_state['source_ensemble']).read_text());followup=json.loads((ROOT/ensemble['source_followup']).read_text());cls.products={p['product_id']:p for p in followup['source_products']}

    def test_exact_scope_and_original_rank_one_pose_provenance(self):
        rows=self.audit['records'];self.assertEqual(len(rows),90);self.assertEqual(Counter(r['role'] for r in rows),{'receptor_stable':60,'tip_sensitive_input_control':30})
        self.assertEqual(len({(r['product_id'],r['panel'],r['variant_id'],r['seed']) for r in rows}),90)
        with (self.source/'winning_poses.csv').open() as f:prior={(r['product_id'],r['panel'],r['variant_id'],int(r['seed'])):r for r in csv.DictReader(f) if r['panel']!='pooled'}
        for row in rows:
            previous=prior[(row['product_id'],row['panel'],row['variant_id'],row['seed'])]
            self.assertEqual(int(previous['pose_index']),row['pose_index']);self.assertEqual(float(previous['score']),row['docking_score_kcal_mol'])
        self.assertFalse(self.audit['new_docking_performed'])

    def test_all_frozen_input_and_output_hashes(self):
        verify_hashes(self.audit['input_sha256']);verify_hashes(self.report['input_sha256'])
        verify_hashes({str((self.output_dir/p).relative_to(ROOT)):h for p,h in self.audit['output_sha256'].items()})
        verify_hashes({str((self.output_dir/p).relative_to(ROOT)):h for p,h in self.report['output_sha256'].items()})
        self.assertEqual(sha(self.output_dir/'audit.json'),self.report['audit_manifest_sha256'])

    def test_convergence_energy_closure_and_same_orbit(self):
        expected={p['product_id']:p['expected_orbit'] for p in self.audit['products']}
        for row in self.audit['records']:
            self.assertEqual(row['strain_status'],'complete')
            for stage,data in row['relaxations'].items():
                self.assertTrue(data['converged']);self.assertEqual(data['assignment_orbit'],expected[row['product_id']])
                self.assertLess(data['fixed_atom_error_A'],1e-7)
                self.assertAlmostEqual(sum(data['energy_kcal_mol'][t] for t in TERMS),data['energy_kcal_mol']['total'],places=5)
            self.assertGreater(row['two_anchor_relaxation_penalty_kcal_mol'],-.05)
            self.assertGreater(row['three_cap_fixed_relaxation_penalty_kcal_mol'],-.05)
        for family in self.report['families']:
            self.assertAlmostEqual(family['prepared_input_reference_excess_kcal_mol']+family['docking_added_intrinsic_energy_kcal_mol']['median'],family['sampled_reference_penalty_kcal_mol']['median'],places=6)

    def test_exported_geometries_and_finite_reference_panel(self):
        rows={r['pose_id']:r for r in self.audit['records']};molecules=list(Chem.SDMolSupplier(str(self.output_dir/'strain_geometries.sdf'),removeHs=False));self.assertEqual(len(molecules),270)
        for mol in molecules:
            row=rows[mol.GetProp('pose_id')];self.assertEqual(plain_smiles(Chem.RemoveHs(mol)),self.products[row['product_id']]['canonical_product_smiles'])
            self.assertEqual(json.loads(mol.GetProp('candidate_aliases')),row['aliases'])
        self.assertEqual(sum(r['kind']=='independent_ETKDG' for r in self.audit['references']),24)
        for p,ref in self.report['reference_minima'].items():
            energies=[r['energy_kcal_mol']['total'] for r in self.audit['references'] if r['product_id']==p]
            energies += [row['relaxations'][s]['energy_kcal_mol']['total'] for row in self.audit['records'] if row['product_id']==p for s in ('two_cap_atoms_fixed','three_cap_atoms_fixed')]
            self.assertAlmostEqual(ref['energy_kcal_mol']['total'],min(energies),places=6)

    def test_observed_contact_persistence_and_modelled_atom_exclusion(self):
        stable=[r for r in self.report['families'] if r['role']=='receptor_stable'];self.assertEqual(len(stable),4)
        for row in stable:
            self.assertEqual(row['rebuilt_atom_contact_poses'],0);self.assertEqual(row['modified_observed_atom_contact_poses'],0);self.assertEqual(row['severe_overlap_winner_poses'],0)
        six=next(r for r in stable if r['product_id'].startswith('candidate_006'))
        h=six['observed_position_persistent_hbonds_shared_across_receptors'];self.assertEqual(len(h),1)
        self.assertEqual(h[0]['signature'],[5,'ligand_donor','A276','OE1']);self.assertEqual(set(h[0]['support_by_variant'].values()),{5})
        for row in stable:
            if row['product_id'].startswith('candidate_053'):self.assertEqual(row['observed_position_persistent_hbonds_shared_across_receptors'],[])

    def test_two_pose_numerical_replays_from_original_heavy_coordinates(self):
        for prefix,panel in [('candidate_006','core_02'),('candidate_053_site_01_stereo_01','core_01')]:
            row=next(r for r in self.audit['records'] if r['product_id'].startswith(prefix) and r['panel']==panel and r['variant_id']=='baseline')
            original=next(m for m in Chem.SDMolSupplier(str(self.source/'poses'/f"{row['product_id']}__baseline__{panel}.sdf")) if int(m.GetProp('seed'))==row['seed'] and int(m.GetProp('rank'))==1)
            context=comparison_context(context_for(self.products[row['product_id']]));model=amide_model(context)
            expected=next(p['expected_orbit'] for p in self.audit['products'] if p['product_id']==row['product_id'])
            mol=canonical_pose(context,original.GetConformer().GetPositions());hm,h=relax(mol,context,model,expected,self.audit['configuration'],'hydrogens_only')
            relaxed,data=relax(hm,context,model,expected,self.audit['configuration'],'two_cap_atoms_fixed')
            self.assertAlmostEqual(h['energy_kcal_mol']['total'],row['relaxations']['hydrogens_only']['energy_kcal_mol']['total'],delta=1e-4)
            self.assertAlmostEqual(data['energy_kcal_mol']['total'],row['relaxations']['two_cap_atoms_fixed']['energy_kcal_mol']['total'],delta=1e-4)


if __name__=='__main__':unittest.main()
