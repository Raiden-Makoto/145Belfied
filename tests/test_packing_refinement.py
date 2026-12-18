"""No-steering force semantics, independent geometry checks and executed artifacts."""
import json,sys,tomllib,unittest
from pathlib import Path
from collections import Counter
from unittest.mock import patch
import numpy as np
from rdkit import Chem
ROOT=Path(__file__).resolve().parents[1];sys.path.insert(0,str(ROOT/'scripts/docking'))
from refine_packing import load_sources,refine_packing,evaluate_packing,contact_profile
from refine_core02 import hydrogen_start
from dock_candidates import sha,verify_hashes,grid_box
from prepare_ligand_ensemble import amide_model
from prepare_candidate_adducts import plain_smiles
from audit_strain_contacts import canonical_pose,energies,TERMS
from inspect_candidate_poses import receptor_context
RUN=ROOT/'runs/2026-12-12_03-20-53.983620Z/packing_refinement/2026-12-18_22-48-03.938994Z'

class PackingRefinement(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.data=json.loads((RUN/'refinement.json').read_text());cls.report=json.loads((RUN/'report.json').read_text());cls.settings=cls.data['configuration']
        cls.audit,_,cls.source,cls.state,cls.product,cls.context,cls.refs,_=load_sources(cls.settings);cls.model=amide_model(cls.context)
        cls.receptors={v['variant_id']:receptor_context(ROOT/v['preparation_dir']) for v in cls.state['variants']}
        cls.boxes={v['variant_id']:grid_box(ROOT/v['preparation_dir']) for v in cls.state['variants']}
        cls.geometries={m.GetProp('refinement_id'):m for m in Chem.SDMolSupplier(str(RUN/'refined_geometries.sdf'),removeHs=False)}

    def original(self,row):
        file=self.source/'poses'/f"{self.product['product_id']}__{row['variant_id']}__core_01.sdf"
        mol=next(m for m in Chem.SDMolSupplier(str(file)) if m.GetProp('rank')=='1' and int(m.GetProp('seed'))==row['seed'])
        return hydrogen_start(canonical_pose(self.context,mol.GetConformer().GetPositions()),self.settings)

    def primary(self):return [r for r in self.data['records'] if r['kind']=='candidate' and r['window_A']==.5 and r['arm']=='pocket_no_contact']

    def test_same_bounded_protocol_without_any_hbond_force_configuration(self):
        old=tomllib.loads((ROOT/'runs/restrained_refinement.toml').read_text())
        for k,v in old.items():
            if k not in ('output_base','product_id','panel') and not k.startswith('contact_'):self.assertEqual(self.settings[k],v)
        self.assertFalse(any(k.startswith('contact_') for k in self.settings));self.assertEqual(self.settings['arms'],['position_only','pocket_no_contact'])
        row=self.primary()[0];mol=self.original(row)
        with self.assertRaises(ValueError):refine_packing(mol,self.context,self.model,self.receptors['baseline'],self.settings,.5,'pocket_contact',self.boxes['baseline'],self.refs)

    def test_one_numerical_replay_cannot_call_hydrogen_bond_steering(self):
        row=self.primary()[0];original=self.original(row);energies(original)
        with patch('refine_core02.target_contact',side_effect=AssertionError('Hydrogen-bond steering was invoked')):
            mol,data=refine_packing(original,self.context,self.model,self.receptors['baseline'],self.settings,.5,'pocket_no_contact',self.boxes['baseline'],self.refs)
        self.assertTrue(data['geometry_ok']);self.assertTrue(data['family_retained']);self.assertFalse(data['contact_restraint_active'])
        self.assertAlmostEqual(data['energy_kcal_mol']['total'],row['energy_kcal_mol']['total'],delta=1e-5)
        self.assertEqual(data['fixed_atom_indices'],row['fixed_atom_indices'])

    def test_geometry_evaluation_rejects_bound_and_covalent_motion(self):
        original=self.original(self.primary()[0]);mol=Chem.Mol(original);n=self.context['n']
        mol.GetConformer().SetAtomPosition(self.context['beta'],np.asarray(mol.GetConformer().GetAtomPosition(self.context['beta']))+[.01,0,0])
        data=evaluate_packing(mol,original,self.context,self.model,self.receptors['baseline'],self.settings,.5,self.boxes['baseline'],self.refs)
        self.assertIn('fixed_covalent_atoms_moved',data['geometry_issues'])
        mol=Chem.Mol(original);i=next(int(i) for i in self.context['ligand_indices'] if int(i)!=self.context['beta'])
        mol.GetConformer().SetAtomPosition(i,np.asarray(mol.GetConformer().GetAtomPosition(i))+[.6,0,0])
        data=evaluate_packing(mol,original,self.context,self.model,self.receptors['baseline'],self.settings,.5,self.boxes['baseline'],self.refs)
        self.assertIn('movement_window_exceeded',data['geometry_issues'])

    def test_family_metric_preserves_receptor_frame(self):
        original=self.original(self.primary()[0]);mol=Chem.Mol(original)
        for i in range(mol.GetNumAtoms()):mol.GetConformer().SetAtomPosition(i,np.asarray(mol.GetConformer().GetAtomPosition(i))+[3.,0,0])
        data=evaluate_packing(mol,original,self.context,self.model,self.receptors['baseline'],self.settings,.5,self.boxes['baseline'],self.refs)
        self.assertFalse(data['family_retained']);self.assertGreater(data['family_reference_rmsd_A']['core01'],2.)

    def test_exact_matrix_all_convergence_and_failed_sensitivity_arms_kept(self):
        rows=self.data['records'];self.assertEqual(len(rows),120);self.assertEqual(len(self.geometries),120)
        self.assertEqual(Counter(r['kind'] for r in rows),{'candidate':90,'native_geometry_control':30});self.assertEqual(len({r['refinement_id'] for r in rows}),120)
        self.assertTrue(all(r['converged'] for r in rows));self.assertFalse(self.data['failures']);self.assertFalse(self.data['new_docking_performed'])
        self.assertTrue(all(not r['contact_restraint_active'] for r in rows))
        failures={(r['window_A'],r['arm']):r['geometry_failure_reasons'] for r in self.report['window_arm_summary']}
        self.assertEqual(failures[(.25,'position_only')],{'movement_window_exceeded':3})
        self.assertEqual(failures[(1.,'position_only')],{'severe_pocket_overlap':9})
        self.assertEqual(len(self.primary()),15);self.assertTrue(self.report['primary_passed'])
        self.assertEqual(set(self.report['primary_success_by_receptor'].values()),{5})
        self.assertEqual(set(self.report['native_success_by_receptor'].values()),{5})
        self.assertTrue(all(r['native_retained'] for r in rows if r['kind']=='native_geometry_control'))

    def test_source_output_and_native_benchmark_integrity(self):
        verify_hashes(self.data['input_sha256']);verify_hashes(self.report['input_sha256'])
        for data in (self.data,self.report):verify_hashes({str((RUN/p).relative_to(ROOT)):h for p,h in data['output_sha256'].items()})
        self.assertEqual(sha(RUN/'refinement.json'),self.report['source_manifest_sha256'])
        self.assertEqual(sha(ROOT/'tools/9BC2/validation/2026-12-18_01-01-17.165669Z/benchmark.json'),'2d82863112866163c0d593de4c9b5f4d57394ad3ac75de57058e04efbab2b98d')

    def test_energy_closure_fixed_sampled_reference_and_no_restraint_addition(self):
        report=json.loads((ROOT/self.settings['source_audit']/'report.json').read_text())
        self.assertEqual(self.data['source_reference_energy_kcal_mol'],report['reference_minima'][self.product['product_id']]['energy_kcal_mol']['total'])
        source={r['pose_id']:r for r in self.audit['records']}
        for r in self.data['records']:
            self.assertAlmostEqual(r['energy_kcal_mol']['total'],sum(r['energy_kcal_mol'][t] for t in TERMS),places=5)
            self.assertAlmostEqual(r['energy_drop_kcal_mol'],r['before_energy_kcal_mol']['total']-r['energy_kcal_mol']['total'],places=6)
            self.assertGreater(r['restraint_energy_kcal_mol'],-.01)
            if r['kind']=='candidate':
                self.assertAlmostEqual(r['before_energy_kcal_mol']['total'],source[r['source_pose_id']]['relaxations']['hydrogens_only']['energy_kcal_mol']['total'],delta=.001)
                self.assertAlmostEqual(r['sampled_reference_penalty_kcal_mol'],r['energy_kcal_mol']['total']-self.data['source_reference_energy_kcal_mol'],places=6)

    def test_independent_primary_geometry_checks_on_exported_structures(self):
        for r in self.primary():
            mol=self.geometries[r['refinement_id']];original=self.original(r)
            checks=evaluate_packing(mol,original,self.context,self.model,self.receptors[r['variant_id']],self.settings,.5,self.boxes[r['variant_id']],self.refs)
            self.assertTrue(checks['geometry_ok'],checks['geometry_issues']);self.assertTrue(checks['family_retained'])
            self.assertFalse(checks['contacts']['template_repaired_contact_atoms']);self.assertFalse(checks['contacts']['modified_observed_contact_atoms'])
            self.assertAlmostEqual(checks['max_ligand_heavy_movement_A'],r['max_ligand_heavy_movement_A'],delta=.0001)
            self.assertEqual(checks['contacts']['observed_position_hbonds'],r['contacts']['observed_position_hbonds'])

    def test_median_baseline_pair_preserves_alias_and_covalent_frame(self):
        eligible=sorted([r for r in self.primary() if r['variant_id']=='baseline' and r['joint_feasible']],key=lambda r:(r['energy_kcal_mol']['total'],r['seed']))
        self.assertEqual(self.report['representative_refinement_id'],eligible[len(eligible)//2]['refinement_id'])
        a=Chem.SDMolSupplier(str(RUN/'refined_representative.sdf'),removeHs=False)[0];b=Chem.SDMolSupplier(str(RUN/'unrefined_matched_control.sdf'),removeHs=False)[0]
        for mol in (a,b):
            self.assertEqual(plain_smiles(Chem.RemoveHs(mol)),self.product['canonical_product_smiles'])
            self.assertEqual(json.loads(mol.GetProp('candidate_aliases')),self.product['aliases'])
        n=self.context['n'];fixed=[n,n+1,n+2,self.context['beta']]
        np.testing.assert_allclose(a.GetConformer().GetPositions()[fixed],b.GetConformer().GetPositions()[fixed],atol=1e-7)

    def test_posthoc_asn_contact_is_not_claimed_persistent_across_receptors(self):
        observations=self.report['posthoc_primary_hbond_signatures'];self.assertEqual(len(observations),1)
        contact=observations[0];self.assertEqual(contact['signature'],[5,'receptor_donor','A333','ND2','observed_position'])
        self.assertEqual(contact['support_by_receptor'],{'baseline':4,'mm_30':2,'mp0':3});self.assertFalse(contact['persistent_in_all_receptors'])
        for row in self.primary():self.assertEqual(row['joint_feasible'],row['geometry_ok'] and row['family_retained'] and row['energy_drop_kcal_mol']>.05)

if __name__=='__main__':unittest.main()
