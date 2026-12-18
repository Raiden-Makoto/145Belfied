"""Executed matrix, native controls, paired exports and numerical replay."""
import json
import sys
import unittest
from collections import Counter
from pathlib import Path
import numpy as np
from rdkit import Chem
ROOT=Path(__file__).resolve().parents[1];sys.path.insert(0,str(ROOT/'scripts/docking'))
from dock_candidates import verify_hashes,sha,context_for,grid_box
from report_shortlist_followup import comparison_context
from prepare_ligand_ensemble import amide_model
from prepare_candidate_adducts import plain_smiles
from audit_strain_contacts import canonical_pose,energies,TERMS
from refine_core02 import hydrogen_start,refine,evaluate,target_contact
from inspect_candidate_poses import receptor_context


class RefinementOutputs(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.output_dir=ROOT/'runs/2026-12-12_03-20-53.983620Z/restrained_refinement/2026-12-18_21-22-33.554419Z';cls.data=json.loads((cls.output_dir/'refinement.json').read_text());cls.report=json.loads((cls.output_dir/'report.json').read_text());cls.settings=cls.data['configuration']
        cls.audit=json.loads((ROOT/cls.settings['source_audit']/'audit.json').read_text());cls.source=ROOT/cls.audit['configuration']['source_run'];s=json.loads((cls.source/'experiment.json').read_text());cls.variants={v['variant_id']:v for v in s['variants']};ens=json.loads((ROOT/s['source_ensemble']).read_text());f=json.loads((ROOT/ens['source_followup']).read_text());cls.product=next(p for p in f['source_products'] if p['product_id']==cls.settings['product_id'])
        cls.context=comparison_context(context_for(cls.product));cls.context.update(beta=cls.product['site_atom_indices'][0],alpha=cls.product['site_atom_indices'][1]);cls.model=amide_model(cls.context)
        cls.geometries={m.GetProp('refinement_id'):m for m in Chem.SDMolSupplier(str(cls.output_dir/'refined_geometries.sdf'),removeHs=False)}

    def original(self,row):
        file=self.source/'poses'/f"{row['product_id']}__{row['variant_id']}__core_02.sdf";mol=next(m for m in Chem.SDMolSupplier(str(file)) if int(m.GetProp('seed'))==row['seed'] and m.GetProp('rank')=='1')
        return hydrogen_start(canonical_pose(self.context,mol.GetConformer().GetPositions()),self.settings)

    def test_complete_preset_matrix_and_no_new_docking(self):
        rows=self.data['records'];self.assertEqual(len(rows),210);self.assertEqual(len({r['refinement_id'] for r in rows}),210)
        self.assertEqual(Counter(r['kind'] for r in rows),{'candidate':180,'native_geometry_control':30});self.assertEqual(len(self.geometries),210)
        self.assertTrue(all(r['converged'] for r in rows));self.assertFalse(self.data['new_docking_performed'])
        for variant in self.variants:
            cases=[r for r in rows if r['kind']=='candidate' and r['variant_id']==variant]
            self.assertEqual(Counter((r['window_A'],r['arm']) for r in cases),{(w,a):5 for w in (.25,.5,1.) for a in ('position_only','pocket_no_contact','pocket_contact','contact_then_release')})
        self.assertTrue(all(r['contact_restraint_active']==(r['arm']=='pocket_contact') for r in rows))

    def test_all_input_output_and_raw_geometry_provenance(self):
        verify_hashes(self.data['input_sha256']);verify_hashes(self.report['input_sha256'])
        verify_hashes({str((self.output_dir/p).relative_to(ROOT)):h for p,h in self.data['output_sha256'].items()});verify_hashes({str((self.output_dir/p).relative_to(ROOT)):h for p,h in self.report['output_sha256'].items()})
        self.assertEqual(sha(self.output_dir/'refinement.json'),self.report['source_manifest_sha256'])

    def test_energy_separation_and_original_audit_reference(self):
        source_rows={r['pose_id']:r for r in self.audit['records']}
        for row in self.data['records']:
            self.assertAlmostEqual(row['energy_kcal_mol']['total'],sum(row['energy_kcal_mol'][t] for t in TERMS),places=5)
            self.assertAlmostEqual(row['energy_drop_kcal_mol'],row['before_energy_kcal_mol']['total']-row['energy_kcal_mol']['total'],places=6)
            self.assertGreater(row['restraint_energy_kcal_mol'],-.01)
            if row['kind']=='candidate':
                self.assertAlmostEqual(row['sampled_reference_penalty_kcal_mol'],row['energy_kcal_mol']['total']-self.data['source_reference_energy_kcal_mol'],places=6)
                self.assertAlmostEqual(row['before_energy_kcal_mol']['total'],source_rows[row['source_pose_id']]['relaxations']['hydrogens_only']['energy_kcal_mol']['total'],delta=.001)

    def test_primary_geometry_and_contact_independently_from_exports(self):
        primary=[r for r in self.data['records'] if r['kind']=='candidate' and r['arm']=='pocket_no_contact' and r['window_A']==.5];self.assertEqual(len(primary),15)
        self.assertTrue(self.report['primary_passed']);self.assertEqual(set(self.report['primary_success_by_receptor'].values()),{5})
        for row in primary:
            original=self.original(row);mol=self.geometries[row['refinement_id']];receptor=receptor_context(ROOT/self.variants[row['variant_id']]['preparation_dir']);box=grid_box(ROOT/self.variants[row['variant_id']]['preparation_dir'])
            qc=evaluate(mol,original,self.context,self.model,receptor,self.settings,.5,'candidate',box)
            self.assertTrue(qc['geometry_ok'],qc['geometry_issues']);self.assertTrue(qc['Gln276_contact']['retained']);self.assertFalse(row['contact_restraint_active'])
            xyz=Chem.RemoveHs(mol).GetConformer().GetPositions();distance=np.linalg.norm(xyz[:self.context['n'],None,:]-receptor['xyz'][None,:,:],axis=2)
            self.assertFalse(any(a['origin']!='observed_position' for a,near in zip(receptor['heavy'],np.any(distance<=4,axis=0)) if near))
        self.assertTrue(all(r['native_retained'] for r in self.data['records'] if r['kind']=='native_geometry_control'))

    def test_representative_is_baseline_median_and_has_matched_control(self):
        candidates=sorted([r for r in self.data['records'] if r['kind']=='candidate' and r['variant_id']=='baseline' and r['window_A']==.5 and r['arm']=='pocket_no_contact' and r['joint_feasible']],key=lambda r:(r['energy_kcal_mol']['total'],r['seed']))
        self.assertEqual(self.report['representative_refinement_id'],candidates[len(candidates)//2]['refinement_id'])
        a=Chem.SDMolSupplier(str(self.output_dir/'refined_representative.sdf'),removeHs=False)[0];b=Chem.SDMolSupplier(str(self.output_dir/'unrefined_matched_control.sdf'),removeHs=False)[0]
        self.assertEqual(plain_smiles(Chem.RemoveHs(a)),self.product['canonical_product_smiles']);self.assertEqual(plain_smiles(Chem.RemoveHs(b)),self.product['canonical_product_smiles'])
        self.assertEqual(json.loads(a.GetProp('candidate_aliases')),json.loads(b.GetProp('candidate_aliases')))
        idx=[self.context['n'],self.context['n']+1,self.context['n']+2,self.context['beta']];np.testing.assert_allclose(a.GetConformer().GetPositions()[idx],b.GetConformer().GetPositions()[idx],atol=1e-7)

    def test_one_primary_numerical_replay(self):
        row=next(r for r in self.data['records'] if r['kind']=='candidate' and r['variant_id']=='baseline' and r['window_A']==.5 and r['arm']=='pocket_no_contact')
        original=self.original(row);energies(original);receptor=receptor_context(ROOT/self.variants['baseline']['preparation_dir']);box=grid_box(ROOT/self.variants['baseline']['preparation_dir'])
        mol,replayed=refine(original,original,self.context,self.model,receptor,self.settings,.5,'pocket_no_contact','candidate',box)
        self.assertAlmostEqual(replayed['energy_kcal_mol']['total'],row['energy_kcal_mol']['total'],delta=1e-4);self.assertTrue(replayed['Gln276_contact']['retained'])


if __name__=='__main__':unittest.main()
