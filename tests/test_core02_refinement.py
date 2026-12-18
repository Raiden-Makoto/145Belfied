"""Restraint semantics and independent geometric evaluation."""
import json
import sys
import tomllib
import unittest
from pathlib import Path
import numpy as np
from rdkit import Chem
ROOT=Path(__file__).resolve().parents[1];sys.path.insert(0,str(ROOT/'scripts/docking'))
from refine_core02 import hydrogen_start,build_field,target_contact,evaluate
from audit_strain_contacts import canonical_pose
from dock_candidates import context_for,grid_box
from report_shortlist_followup import comparison_context
from prepare_ligand_ensemble import amide_model
from inspect_candidate_poses import receptor_context


class RefinementSemantics(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.settings=tomllib.loads((ROOT/'runs/restrained_refinement.toml').read_text());audit=json.loads((ROOT/cls.settings['source_audit']/'audit.json').read_text());source=ROOT/audit['configuration']['source_run'];s=json.loads((source/'experiment.json').read_text());ens=json.loads((ROOT/s['source_ensemble']).read_text());f=json.loads((ROOT/ens['source_followup']).read_text());product=next(p for p in f['source_products'] if p['product_id']==cls.settings['product_id'])
        cls.context=comparison_context(context_for(product));cls.context.update(beta=product['site_atom_indices'][0],alpha=product['site_atom_indices'][1]);cls.model=amide_model(cls.context)
        cls.prep=ROOT/s['variants'][0]['preparation_dir'];cls.receptor=receptor_context(cls.prep);cls.box=grid_box(cls.prep)
        mol=next(m for m in Chem.SDMolSupplier(str(source/'poses'/f"{product['product_id']}__baseline__core_02.sdf")) if m.GetProp('rank')=='1')
        cls.original=hydrogen_start(canonical_pose(cls.context,mol.GetConformer().GetPositions()),cls.settings)

    def field(self,mol,original,arm):return build_field(mol,original,self.context,self.model,self.receptor,self.settings,.5,arm,'candidate')[0]

    def movable_atom(self):
        excluded={self.context['n'],self.context['n']+1,self.context['n']+2,self.context['beta'],self.context['alpha']}
        for spec in self.model['specs']:excluded.update(spec['indices']);excluded.add(spec['oxygen'])
        return next(int(i) for i in self.context['ligand_indices'] if int(i) not in excluded)

    def test_position_centres_remain_at_original_geometry_after_restart(self):
        mol=Chem.Mol(self.original);i=self.movable_atom();mol.GetConformer().SetAtomPosition(i,np.asarray(mol.GetConformer().GetAtomPosition(i))+np.asarray([.7,0,0]))
        original_field=self.field(mol,self.original,'position_only');reset_field=self.field(mol,mol,'position_only')
        self.assertGreater(original_field.CalcEnergy()-reset_field.CalcEnergy(),1.)

    def test_contact_terms_are_absent_after_contact_release(self):
        mol=Chem.Mol(self.original);h=target_contact(mol,self.receptor)['hydrogen_index'];n=mol.GetConformer().GetAtomPosition(5);v=np.asarray(mol.GetConformer().GetAtomPosition(h))-np.asarray(n);mol.GetConformer().SetAtomPosition(h,np.asarray(n)-v)
        no_contact=self.field(mol,self.original,'pocket_no_contact');released=self.field(mol,self.original,'contact_then_release');guided=self.field(mol,self.original,'pocket_contact')
        self.assertAlmostEqual(no_contact.CalcEnergy(),released.CalcEnergy(),places=6)
        self.assertGreater(guided.CalcEnergy()-no_contact.CalcEnergy(),.1)

    def test_hbond_evaluation_uses_hydrogen_orientation(self):
        mol=Chem.Mol(self.original);contact=target_contact(mol,self.receptor);self.assertTrue(contact['retained']);h=contact['hydrogen_index'];n=np.asarray(mol.GetConformer().GetAtomPosition(5));v=np.asarray(mol.GetConformer().GetAtomPosition(h))-n;mol.GetConformer().SetAtomPosition(h,n-v)
        flipped=target_contact(mol,self.receptor);self.assertFalse(flipped['retained']);self.assertAlmostEqual(flipped['DA_A'],contact['DA_A'])

    def test_evaluation_rejects_displacement_and_covalent_atom_motion(self):
        mol=Chem.Mol(self.original);i=self.movable_atom();mol.GetConformer().SetAtomPosition(i,np.asarray(mol.GetConformer().GetAtomPosition(i))+np.asarray([.6,0,0]))
        result=evaluate(mol,self.original,self.context,self.model,self.receptor,self.settings,.5,'candidate',self.box)
        self.assertIn('movement_window_exceeded',result['geometry_issues'])
        mol=Chem.Mol(self.original);i=self.context['beta'];mol.GetConformer().SetAtomPosition(i,np.asarray(mol.GetConformer().GetAtomPosition(i))+np.asarray([.01,0,0]))
        result=evaluate(mol,self.original,self.context,self.model,self.receptor,self.settings,.5,'candidate',self.box)
        self.assertIn('fixed_covalent_atoms_moved',result['geometry_issues'])


if __name__=='__main__':unittest.main()
