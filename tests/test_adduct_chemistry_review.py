"""Check review rules on chemically distinct controls, not catalog names alone."""
import sys
import unittest
from pathlib import Path
from rdkit import Chem

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / 'scripts/docking'))
from review_candidate_adducts import basic_amines, chemical_features, stereo_review, recommendation, catalog, alert_details, grid_type


class ChemistryReviewRules(unittest.TestCase):
    def test_basic_amine_is_distinguished_from_amide_and_sulfonamide(self):
        for smiles in ('CN(C)C', 'CC(=O)N1CCN(C)CC1'):
            self.assertEqual(len(basic_amines(Chem.MolFromSmiles(smiles))), 1)
        for smiles in ('CC(=O)N(C)C', 'CC(=O)N1CCN(C(C)=O)CC1', 'CS(=O)(=O)NC', 'CC(=O)NNC'):
            self.assertEqual(basic_amines(Chem.MolFromSmiles(smiles)), [])

    def test_gpu_ring_pseudoatoms_do_not_require_literal_maps(self):
        self.assertEqual(grid_type('CG0'), 'C')
        self.assertEqual(grid_type('CG9'), 'C')
        self.assertIsNone(grid_type('G0'))
        self.assertEqual(grid_type('NA'), 'NA')
        self.assertEqual(grid_type('CGz'), 'CGz')

    def test_acidic_tetrazole_not_n_substituted_tetrazole(self):
        self.assertTrue(chemical_features(Chem.MolFromSmiles('Cc1nnn[nH]1'))['acidic_tetrazole_rings'])
        self.assertFalse(chemical_features(Chem.MolFromSmiles('Cc1nnn(C)n1'))['acidic_tetrazole_rings'])

    def test_relative_cyclohexane_stereo_not_waived_as_adamantane(self):
        extra = stereo_review(Chem.MolFromSmiles('CC1CCC(N)CC1'))
        self.assertEqual(len(extra['additional_dependent_ring_sites']), 2)
        cage = stereo_review(Chem.MolFromSmiles('NC12CC3CC(CC(C3)C1)C2'))
        self.assertFalse(cage['additional_dependent_ring_sites'])
        self.assertTrue(cage['topology_fixed_adamantane_sites'])

    def test_hydrazide_alert_uses_actual_matched_atoms(self):
        mol = Chem.MolFromSmiles('C=CC(=O)NN(C)C')
        entries = alert_details(mol, catalog('BRENK'))
        entry = next(e for e in entries if e['name']=='Oxygen-nitrogen_single_bond')
        self.assertEqual([mol.GetAtomWithIdx(i).GetSymbol() for i in entry['matches'][0]], ['N', 'N'])
        self.assertTrue(chemical_features(mol)['hydrazides'])

    def test_pilot_recommendation_does_not_authorize_docking(self):
        features = chemical_features(Chem.MolFromSmiles('C=CC(=O)NCC(=O)N1CCN(C(C)=O)CC1'))
        variant = {'geometry_checks': {'cis_secondary_amides': [], 'technical_issues': []}}
        action, reasons = recommendation(features, [variant], {'prepared_pending_chemistry_review'})
        self.assertEqual(action, 'consider_for_pilot')
        self.assertFalse(reasons)
        variant['geometry_checks']['cis_secondary_amides'] = [{'degrees': 4}]
        self.assertEqual(recommendation(features, [variant], {'prepared_pending_chemistry_review'})[0], 'defer_pending_preparation')
        self.assertEqual(recommendation(chemical_features(Chem.MolFromSmiles('CCC(=O)N')), [], {'separate_reactivity_review'})[0], 'separate_method_review')


if __name__ == '__main__':
    unittest.main()
