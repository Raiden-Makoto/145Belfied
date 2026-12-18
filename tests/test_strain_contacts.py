"""Physical invariants of the capped-adduct relaxation diagnostic."""
import sys
import unittest
from pathlib import Path
import numpy as np
from rdkit import Chem
from rdkit.Chem import AllChem
from rdkit.Chem.rdMolTransforms import GetDihedralDeg
ROOT=Path(__file__).resolve().parents[1];sys.path.insert(0,str(ROOT/'scripts/docking'))
from audit_strain_contacts import energies,properties,relax


class StrainDiagnosticRules(unittest.TestCase):
    def setUp(self):
        m=Chem.AddHs(Chem.MolFromSmiles('CCCC'));AllChem.EmbedMolecule(m,randomSeed=42);AllChem.MMFFOptimizeMolecule(m)
        heavy=Chem.RemoveHs(m);self.context={'molecule':heavy,'n':1};self.mol=heavy
        self.model={'specs':[],'variable_spec_indices':[],'masks':[[]]}
        self.settings={'max_iterations':6000,'minimization_blocks':2,'amide_window_degrees':5.,'amide_force_constant':100.}

    def test_hydrogen_optimization_keeps_all_heavy_coordinates(self):
        before=self.mol.GetConformer().GetPositions().copy();m,data=relax(self.mol,self.context,self.model,[],self.settings,'hydrogens_only')
        np.testing.assert_allclose(Chem.RemoveHs(m).GetConformer().GetPositions(),before,atol=1e-9)
        self.assertTrue(data['converged']);self.assertEqual(data['fixed_atom_indices'],[0,1,2,3])

    def test_decomposition_closes_and_excludes_artificial_restraint_energy(self):
        mol=Chem.AddHs(self.mol,addCoords=True);values=energies(mol)
        self.assertAlmostEqual(values['total'],sum(v for k,v in values.items() if k!='total'),places=6)
        field=AllChem.MMFFGetMoleculeForceField(mol,properties(mol));angle=GetDihedralDeg(mol.GetConformer(),0,1,2,3)
        field.MMFFAddTorsionConstraint(0,1,2,3,True,80.,100.,100.)
        self.assertGreater(field.CalcEnergy()-values['total'],1.)
        self.assertAlmostEqual(energies(mol)['total'],values['total'],places=6)

    def test_relaxation_releases_deliberate_bond_distortion_and_keeps_anchors(self):
        conf=self.mol.GetConformer();p=np.asarray(conf.GetAtomPosition(0));conf.SetAtomPosition(0,p+np.asarray([.5,.2,0.]))
        hm,h=relax(self.mol,self.context,self.model,[],self.settings,'hydrogens_only')
        m,d=relax(hm,self.context,self.model,[],self.settings,'two_cap_atoms_fixed')
        self.assertGreater(h['energy_kcal_mol']['total']-d['energy_kcal_mol']['total'],1.)
        np.testing.assert_allclose(m.GetConformer().GetPositions()[[1,2]],hm.GetConformer().GetPositions()[[1,2]],atol=1e-9)

    def test_three_cap_control_keeps_an_extra_point_fixed(self):
        hm,h=relax(self.mol,self.context,self.model,[],self.settings,'hydrogens_only');m,d=relax(hm,self.context,self.model,[],self.settings,'three_cap_atoms_fixed')
        self.assertEqual(d['fixed_atom_indices'],[1,2,3]);np.testing.assert_allclose(m.GetConformer().GetPositions()[[1,2,3]],hm.GetConformer().GetPositions()[[1,2,3]],atol=1e-9)


if __name__=='__main__':unittest.main()
