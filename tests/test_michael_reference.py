"""Class-matched reference chemistry and generic evaluator checks."""
import csv
import json
import sys
import unittest
from pathlib import Path

import gemmi
import numpy as np
from rdkit import Chem
from meeko import PDBQTMolecule,RDKitMolCreate

ROOT=Path(__file__).resolve().parents[1]
sys.path.insert(0,str(ROOT/'scripts/docking'))
from run_redocking import analysis_context
from peptide_geometry import rotatable_amides
from validate_ranking import selected_atoms,coordinates


class MichaelReferenceChecks(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.prep=ROOT/'tools/9BC2/redocking'
        cls.native=Chem.RemoveHs(Chem.SDMolSupplier(str(cls.prep/'native_adduct_bound.sdf'),removeHs=False)[0])
        with (cls.prep/'native_atom_mapping.csv').open() as handle:cls.mapping=list(csv.DictReader(handle))
        cls.report=json.loads((cls.prep/'preparation.json').read_text())

    def test_five_character_component_and_saturated_product(self):
        self.assertTrue(any(r['resname']=='A1ALE' for r in self.mapping))
        self.assertEqual(self.native.GetNumAtoms(),53)
        self.assertEqual(Chem.GetFormalCharge(self.native),0)
        indices={(r['chain'],int(r['resno']),r['atom_name']):int(r['rdkit_index']) for r in self.mapping}
        self.assertEqual(self.native.GetBondBetweenAtoms(indices[('A',277,'SG')],indices[('E',3,'CD')]).GetBondType(),Chem.BondType.SINGLE)
        self.assertEqual(self.native.GetBondBetweenAtoms(indices[('E',3,'CD')],indices[('E',3,'CE')]).GetBondType(),Chem.BondType.SINGLE)
        self.assertEqual(len(Chem.FindMolChiralCenters(self.native)),6)

    def test_roundtrip_and_rigid_amides(self):
        mol=Chem.RemoveHs(RDKitMolCreate.from_pdbqt_mol(PDBQTMolecule.from_file(str(self.prep/'adduct_flex.pdbqt')),keep_flexres=True)[0])
        self.assertEqual(Chem.MolToSmiles(mol),Chem.MolToSmiles(self.native))
        self.assertEqual(rotatable_amides(self.prep/'adduct_flex.pdbqt'),[])

    def test_generic_evaluator_uses_actual_product_atoms_and_stereocenters(self):
        context=analysis_context(self.prep,{'ligand_heavy_atoms':50})
        self.assertEqual(len(context['ligand_indices']),50)
        self.assertEqual(len(context['chiral_expected']),6)
        row=next(r for r in self.mapping if r['chain']=='E' and r['resno']=='3' and r['atom_name']=='CD')
        self.assertEqual(context['ce'],int(row['rdkit_index']))
        self.assertEqual(context['target'],'9BC2')
        self.assertGreater(self.report['initial_ligand_rmsd_angstrom'],5)

    def test_repair_preserves_observed_coordinates_and_residue_identity(self):
        block=gemmi.cif.read_file(str(ROOT/'tools/9BC2/9BC2.cif')).sole_block();structure=gemmi.make_structure_from_block(block)
        source=selected_atoms(structure.make_pdb_string().splitlines(),'A',True)
        observed={(int(l[22:26]),l[12:16].strip()):coordinates(l) for l in source}
        repaired=[l for l in (self.prep/'raw/protein_input.pdb').read_text().splitlines() if l.startswith('ATOM  ')]
        actual={(int(l[22:26]),l[12:16].strip()):coordinates(l) for l in repaired}
        for key,pos in observed.items():np.testing.assert_array_equal(actual[key],pos)
        self.assertEqual(len(actual)-len(observed),52)
        self.assertEqual({l[17:20] for l in repaired if int(l[22:26])==224},{'VAL'})
        self.assertEqual(self.report['repair_sources']['224'],'3S3J')


if __name__=='__main__':unittest.main()
