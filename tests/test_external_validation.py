"""Independent-test input chemistry, repair geometry, and source preservation."""
import sys
import unittest
from pathlib import Path

import gemmi
import numpy as np
from rdkit import Chem

ROOT=Path(__file__).resolve().parents[1]
sys.path.insert(0,str(ROOT/'scripts/docking'))
from validate_ranking import selected_atoms,build_adduct,coordinates,rotate_group


class ExternalValidationInputs(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.source=ROOT/'tools/3S3J'
        cls.lines=(cls.source/'3S3J.pdb').read_text().splitlines()
        cls.block=gemmi.cif.read_file(str(cls.source/'3S3J.cif')).sole_block()
        cls.ligand=selected_atoms(cls.lines,'B');cls.protein=selected_atoms(cls.lines,'A',True)
        cls.native,cls.indices,cls.chiral,cls.amides,cls.leaving,_=build_adduct(cls.ligand,cls.protein,cls.block)
        candidates=sorted((cls.source/'validation').glob('*/repair_atoms.csv'))
        cls.prepared=candidates[-1].parent

    def test_assembled_product_chemistry_and_terminal_charge(self):
        self.assertEqual(len(self.ligand),42);self.assertEqual(self.native.GetNumHeavyAtoms(),45)
        self.assertEqual(Chem.GetFormalCharge(self.native),-1)
        self.assertEqual(len(self.chiral),4);self.assertTrue(all(code=='S' for _,code in self.chiral))
        self.assertEqual(len(self.amides),4)
        self.assertEqual(self.native.GetAtomWithIdx(self.indices[('B',281,'OXT')]).GetFormalCharge(),-1)
        for key in [('B',278,'N2'),('B',278,'N3'),('B',277,'CL1')]:self.assertNotIn(key,self.indices)

    def test_repair_preserves_every_observed_heavy_coordinate(self):
        repaired=(self.prepared/'raw/protein_input.pdb').read_text().splitlines()
        observed={(int(l[22:26]),l[12:16].strip()):coordinates(l) for l in self.protein}
        actual={(int(l[22:26]),l[12:16].strip()):coordinates(l) for l in repaired if l.startswith('ATOM  ')}
        self.assertEqual(len(actual)-len(observed),120)
        for key,position in observed.items():np.testing.assert_array_equal(position,actual[key])

    def test_rotamer_rotation_preserves_attachment_and_bonds(self):
        xyz=np.array([[0.,0.,0.],[0.,0.,1.],[1.,0.,1.],[1.,1.,1.]])
        rotated=rotate_group(xyz,[2,3],0,1,np.pi/2)
        np.testing.assert_allclose(rotated[:2],xyz[:2],atol=1e-12)
        np.testing.assert_allclose(rotated[2],[0,1,1],atol=1e-12)
        for a,b in [(1,2),(2,3)]:self.assertAlmostEqual(np.linalg.norm(xyz[a]-xyz[b]),np.linalg.norm(rotated[a]-rotated[b]))
        np.testing.assert_array_equal(xyz,np.array([[0.,0.,0.],[0.,0.,1.],[1.,0.,1.],[1.,1.,1.]]))

    def test_all_added_atom_bonds_preserve_template_lengths(self):
        donor_lines=(ROOT/'tools/2Q3Z/2Q3Z.pdb').read_text().splitlines()
        donor={(int(l[22:26]),l[12:16].strip()):coordinates(l) for l in donor_lines if l.startswith('ATOM  ') and l[21]=='A'}
        repaired=[l for l in (self.prepared/'raw/protein_input.pdb').read_text().splitlines() if l.startswith('ATOM  ')]
        actual={(int(l[22:26]),l[12:16].strip()):coordinates(l) for l in repaired}
        observed={(int(l[22:26]),l[12:16].strip()) for l in self.protein}
        for line in repaired:
            res=int(line[22:26]);comp=line[17:20].strip()
            for row in self.block.find('_chem_comp_bond.',['comp_id','atom_id_1','atom_id_2']):
                if row[0]!=comp:continue
                a,b=(res,row[1]),(res,row[2])
                if a in actual and b in actual and (a not in observed or b not in observed):
                    self.assertLess(abs(np.linalg.norm(actual[a]-actual[b])-np.linalg.norm(donor[a]-donor[b])),.003)


if __name__=='__main__':unittest.main()
