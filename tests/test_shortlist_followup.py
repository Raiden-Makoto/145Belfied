"""Follow-up scope and amide-preparation safeguards."""
import copy
import json
import sys
import tomllib
import unittest
from pathlib import Path

from rdkit import Chem
from rdkit.Chem import AllChem
from rdkit.Chem.rdMolTransforms import SetDihedralDeg

ROOT=Path(__file__).resolve().parents[1]
sys.path.insert(0,str(ROOT/'scripts/docking'))
from followup_shortlist import selected_source_products, secondary_cis_amides


class FollowupSafeguards(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.config=tomllib.loads((ROOT/'runs/shortlist_followup.toml').read_text())
        cls.shortlist=json.loads((ROOT/cls.config['shortlist']).read_text())
        inspection=json.loads((ROOT/cls.shortlist['source_inspection']).read_text())
        cls.pilot=json.loads((ROOT/inspection['docking_run']/'docking.json').read_text())

    def test_scope_retains_all_six_products_and_eight_variant_links(self):
        original=copy.deepcopy(self.pilot)
        products=selected_source_products(self.shortlist,self.pilot)
        self.assertEqual(len(products),6)
        self.assertEqual(sum(len(p['aliases']) for p in products),8)
        self.assertEqual({a['candidate_index'] for p in products for a in p['aliases']},{6,12,39,53})
        self.assertEqual(original,self.pilot)

    def test_alias_tampering_is_rejected(self):
        changed=copy.deepcopy(self.shortlist);changed['shortlist'][0]['aliases']=[]
        with self.assertRaises(ValueError):selected_source_products(changed,self.pilot)

    def test_declared_budget_and_independent_random_seeds(self):
        self.assertEqual(len(set(self.config['seeds'])),5)
        self.assertFalse(set(self.config['seeds']) & set(self.pilot['configuration']['seeds']))
        self.assertEqual(6*2*len(self.config['seeds'])*self.config['runs_per_seed'],3000)

    def test_cis_secondary_amide_is_not_silently_frozen(self):
        mol=Chem.AddHs(Chem.MolFromSmiles('CC(=O)NCC'))
        params=AllChem.ETKDGv3();params.randomSeed=17
        self.assertEqual(AllChem.EmbedMolecule(mol,params),0)
        SetDihedralDeg(mol.GetConformer(),0,1,3,4,0)
        self.assertTrue(secondary_cis_amides(mol))
        SetDihedralDeg(mol.GetConformer(),0,1,3,4,180)
        self.assertFalse(secondary_cis_amides(mol))


if __name__=='__main__':unittest.main()
