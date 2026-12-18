"""Audit the saved chemistry products and real Meeko inputs after preparation."""
import csv
import hashlib
import json
import sys
import unittest
from pathlib import Path

import numpy as np
from rdkit import Chem
from meeko import PDBQTMolecule, RDKitMolCreate

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / 'scripts/docking'))
from prepare_candidate_adducts import plain_smiles, michael_sites
from peptide_geometry import rotatable_amides


class CandidateAdductOutputs(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        outputs = ROOT / 'runs/2026-12-12_03-20-53.983620Z/docking_readiness/adducts'
        finished = [p for p in outputs.glob('*/preparation.json')
                    if json.loads(p.read_text())['status'] == 'complete']
        if not finished:
            raise RuntimeError('Run candidate adduct preparation before these artifact checks')
        cls.folder = sorted(finished)[-1].parent
        cls.manifest = json.loads((cls.folder / 'preparation.json').read_text())
        with (cls.folder / 'adduct_review.csv').open() as handle:
            cls.rows = list(csv.DictReader(handle))
        cls.products = {m.GetProp('_Name'): m for m in Chem.SDMolSupplier(str(cls.folder / 'product_hypotheses.sdf'))}

    def test_all_candidates_retained_and_products_audited(self):
        self.assertEqual(len({r['candidate_index'] for r in self.rows}), 54)
        self.assertEqual(len({r['candidate_index'] for r in self.rows if r['variant_id']}), 39)
        self.assertEqual(len(self.products), self.manifest['product_variant_count'])
        self.assertTrue(all(r['chemistry_approved'] == 'False' and r['docking_performed'] == 'False' for r in self.rows))
        for relative, expected in self.manifest['output_sha256'].items():
            self.assertEqual(hashlib.sha256((self.folder / relative).read_bytes()).hexdigest(), expected)

    def test_each_product_has_exactly_the_intended_single_addition(self):
        for row in self.rows:
            if not row['variant_id']:
                continue
            product = self.products[row['variant_id']]
            parent = Chem.MolFromSmiles(row['parent_smiles'])
            beta, alpha, carbonyl, oxygen = json.loads(row['site_atom_indices'])
            n = parent.GetNumAtoms()
            self.assertEqual(product.GetNumAtoms(), n + 3)
            self.assertEqual(product.GetBondBetweenAtoms(beta, alpha).GetBondType(), Chem.BondType.SINGLE)
            self.assertEqual(product.GetBondBetweenAtoms(n+2, beta).GetBondType(), Chem.BondType.SINGLE)
            self.assertEqual(product.GetAtomWithIdx(n+2).GetSymbol(), 'S')
            self.assertEqual(Chem.GetFormalCharge(product), Chem.GetFormalCharge(parent))
            self.assertEqual(plain_smiles(product), row['product_smiles'])
            self.assertEqual(len(michael_sites(product)), int(row['site_count']) - 1)

    def test_held_chemistry_has_no_docking_input(self):
        for row in self.rows:
            if row['status'] == 'held_for_review':
                self.assertTrue(row['review_reasons'])
                self.assertFalse((self.folder / row['variant_id'] / 'docking_input').exists())

    def test_real_inputs_roundtrip_stereo_and_fix_only_protein_anchors(self):
        reference = Chem.SDMolSupplier(str(ROOT / 'tools/9BC2/redocking/native_adduct_bound.sdf'))[0]
        with (ROOT / 'tools/9BC2/redocking/native_atom_mapping.csv').open() as handle:
            mapping = list(csv.DictReader(handle))
        reference_ids = [int(next(r for r in mapping if r['role'] == 'cysteine_anchor'
                                 and r['atom_name'] == name)['rdkit_index']) for name in ('CA', 'CB')]
        count = 0
        for row in self.rows:
            if row['status'] != 'prepared_pending_chemistry_review':
                continue
            count += 1
            folder = self.folder / row['variant_id'] / 'docking_input'
            sdf = Chem.SDMolSupplier(str(folder / 'adduct_start.sdf'))[0]
            expected = self.products[row['variant_id']]
            self.assertEqual(plain_smiles(sdf), plain_smiles(expected))
            self.assertFalse(any(c == '?' for _, c in Chem.FindMolChiralCenters(sdf, includeUnassigned=True)))
            self.assertEqual(rotatable_amides(folder / 'adduct_flex.pdbqt'), [])
            recovered = RDKitMolCreate.from_pdbqt_mol(PDBQTMolecule.from_file(str(folder / 'adduct_flex.pdbqt')),
                                                     keep_flexres=True)[0]
            self.assertEqual(plain_smiles(Chem.RemoveHs(recovered)), plain_smiles(expected))
            n = Chem.MolFromSmiles(row['parent_smiles']).GetNumAtoms()
            np.testing.assert_allclose(sdf.GetConformer().GetPositions()[[n, n+1]],
                                       reference.GetConformer().GetPositions()[reference_ids], atol=0.00011)
        self.assertGreater(count, 0)


if __name__ == '__main__':
    unittest.main()
