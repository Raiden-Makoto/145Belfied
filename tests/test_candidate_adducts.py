"""Check actual reaction chemistry, site separation, and stereo bookkeeping."""
import sys
import unittest
from pathlib import Path

from rdkit import Chem
from rdkit.Chem import rdMolDescriptors

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / 'scripts/docking'))
from prepare_candidate_adducts import michael_sites, product_variants, plain_smiles, mapped_smiles


class CandidateAdductChemistry(unittest.TestCase):
    def products(self, smiles):
        parent = Chem.MolFromSmiles(smiles)
        return parent, list(product_variants(parent, michael_sites(parent)[0]))

    def test_terminal_acrylamide_product_and_atom_balance(self):
        parent, variants = self.products('C=CC(=O)N')
        self.assertEqual(len(variants), 1)
        product, centers = variants[0]
        self.assertEqual(plain_smiles(product), Chem.MolToSmiles(Chem.MolFromSmiles('CCSCCC(=O)N')))
        self.assertEqual(rdMolDescriptors.CalcMolFormula(parent), 'C3H5NO')
        self.assertEqual(rdMolDescriptors.CalcMolFormula(product), 'C5H11NOS')
        self.assertEqual(centers, [])
        mapped = Chem.MolFromSmiles(mapped_smiles(product))
        self.assertEqual(sorted(a.GetAtomMapNum() for a in mapped.GetAtoms()), list(range(1, product.GetNumAtoms()+1)))

    def test_symmetric_cage_does_not_gain_artificial_stereocenters(self):
        _, variants = self.products('C=CC(=O)NC12CC3CC(CC(C3)C1)C2')
        self.assertEqual(len(variants), 1)
        self.assertEqual(variants[0][1], [])

    def test_reconstructed_symmetric_tags_do_not_hide_real_stereo(self):
        a = Chem.MolFromSmiles('N[C@H](C)C(=O)N[C@]12C[C@H]3C[C@H](C[C@H](C3)C1)C2')
        b = Chem.MolFromSmiles('N[C@H](C)C(=O)NC12CC3CC(CC(C3)C1)C2')
        flipped = Chem.MolFromSmiles('N[C@@H](C)C(=O)NC12CC3CC(CC(C3)C1)C2')
        self.assertEqual(plain_smiles(a), plain_smiles(b))
        self.assertNotEqual(plain_smiles(a), plain_smiles(flipped))

    def test_beta_substitution_enumerates_both_faces(self):
        parent, variants = self.products('C/C=C/C(=O)N')
        self.assertEqual(len(variants), 2)
        self.assertEqual({dict(Chem.FindMolChiralCenters(m))[1] for m, _ in variants}, {'R', 'S'})
        self.assertTrue(all(new == [1] for _, new in variants))

    def test_alpha_substitution_and_two_new_centers(self):
        _, alpha = self.products('C=C(C)C(=O)N')
        self.assertEqual(len(alpha), 2)
        _, both = self.products('CC=C(C)C(=O)N')
        self.assertEqual(len(both), 4)
        self.assertTrue(all(len(new) == 2 for _, new in both))

    def test_existing_configurations_are_preserved_and_not_enumerated(self):
        parent, variants = self.products('C=CC(=O)N[C@@H](C)O')
        i = Chem.FindMolChiralCenters(parent)[0][0]
        self.assertEqual(len(variants), 1)
        self.assertEqual(variants[0][0].GetAtomWithIdx(i).GetChiralTag(), parent.GetAtomWithIdx(i).GetChiralTag())
        parent, unspecified = self.products('C=CC(=O)NC(C)O')
        self.assertEqual(len(unspecified), 1)
        self.assertIn('?', dict(Chem.FindMolChiralCenters(unspecified[0][0], includeUnassigned=True)).values())

    def test_multiple_sites_are_separate_mono_adducts(self):
        parent = Chem.MolFromSmiles('C=CC(=O)NCCC(=O)C=C')
        sites = michael_sites(parent)
        self.assertEqual(len(sites), 2)
        products = [list(product_variants(parent, site))[0][0] for site in sites]
        self.assertNotEqual(plain_smiles(products[0]), plain_smiles(products[1]))
        for product in products:
            self.assertEqual(product.GetNumAtoms(), parent.GetNumAtoms()+3)
            self.assertEqual(len(michael_sites(product)), 1)

    def test_other_stereo_and_parent_charge_survive(self):
        parent, variants = self.products('C=CC(=O)NCC/C=C/C[NH3+]')
        product = variants[0][0]
        self.assertEqual(Chem.GetFormalCharge(product), 1)
        self.assertEqual(sum(b.GetStereo()==Chem.BondStereo.STEREOE for b in product.GetBonds()), 1)
        self.assertEqual(sum(a.GetAtomicNum()==16 for a in product.GetAtoms()), 1)

    def test_nonactivated_alkene_not_attached(self):
        for smiles in ('CC(=O)N', 'C=CCN', 'C=CS(=O)(=O)N'):
            self.assertEqual(michael_sites(Chem.MolFromSmiles(smiles)), [])


if __name__ == '__main__':
    unittest.main()
