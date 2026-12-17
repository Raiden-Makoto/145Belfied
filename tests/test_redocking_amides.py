"""Regression checks for the tertiary-amide preparation defect."""
import sys
import tempfile
import unittest
from pathlib import Path

ROOT=Path(__file__).resolve().parents[1]
sys.path.insert(0,str(ROOT/'scripts/docking'))
from peptide_geometry import rotatable_amides, torsion_bonds
from diagnose_redocking import correct_native_frame, peptide_dihedrals
from run_redocking import analysis_context, analyze_seed
from meeko import PDBQTMolecule,RDKitMolCreate
from rdkit import Chem
import numpy as np

PREP=ROOT/'tools/2Q3Z/redocking'
VARIANT=PREP/'diagnostics/amide_rigidified'


class AmidePreparationChecks(unittest.TestCase):
    def test_original_defect_is_detected_and_control_removes_it(self):
        self.assertEqual(len(rotatable_amides(PREP/'adduct_flex.pdbqt')),2)
        self.assertEqual(rotatable_amides(VARIANT/'adduct_flex.pdbqt'),[])

    def test_only_the_two_amide_branches_are_removed(self):
        original=torsion_bonds(PREP/'adduct_flex.pdbqt')
        corrected=torsion_bonds(VARIANT/'adduct_flex.pdbqt')
        self.assertEqual(len(original),21);self.assertEqual(len(corrected),19)
        self.assertEqual(corrected-original,set())
        smiles=PDBQTMolecule.from_file(str(PREP/'adduct_flex.pdbqt'))._pose_data['smiles'][0]
        molecule=Chem.MolFromSmiles(smiles)
        amides={frozenset((c+1,n+1)) for c,o,n in molecule.GetSubstructMatches(Chem.MolFromSmarts('[#6](=[#8])-[#7]'))}
        self.assertEqual(original-corrected,original & amides)
        # Rigid-body serialization can renumber atoms; compare complete atom payloads.
        payload=lambda p:sorted(l[12:] for l in p.read_text().splitlines() if l.startswith(('ATOM  ','HETATM')))
        self.assertEqual(payload(PREP/'adduct_flex.pdbqt'),payload(VARIANT/'adduct_flex.pdbqt'))

    def test_native_scoring_control_retains_crystal_frame(self):
        native=Chem.RemoveHs(Chem.SDMolSupplier(str(PREP/'native_adduct_bound.sdf'),removeHs=False)[0])
        with tempfile.TemporaryDirectory() as directory:
            path=Path(directory)/'native.pdbqt'
            residual=correct_native_frame(PREP/'diagnostics/raw/native_flex.pdbqt',path)
            mol=Chem.RemoveHs(RDKitMolCreate.from_pdbqt_mol(PDBQTMolecule.from_file(str(path)),keep_flexres=True)[0])
            match=mol.GetSubstructMatch(native,useChirality=True)
            delta=mol.GetConformer().GetPositions()[list(match)]-native.GetConformer().GetPositions()
            self.assertLess(residual,.002)
            self.assertLess(np.max(np.linalg.norm(delta,axis=1)),.003)

    def test_control_activates_post_docking_amide_geometry_guard(self):
        context=analysis_context(VARIANT,{'ligand_heavy_atoms':46})
        self.assertTrue(context['fixed_amides'])
        self.assertFalse(analysis_context(PREP,{'ligand_heavy_atoms':46})['fixed_amides'])


if __name__=='__main__': unittest.main()
