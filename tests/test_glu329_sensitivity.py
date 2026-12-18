"""Constrained receptor changes and correctly qualified family comparisons."""
import json
import sys
import unittest
from pathlib import Path
import numpy as np

ROOT=Path(__file__).resolve().parents[1];sys.path.insert(0,str(ROOT/'scripts/docking'))
from glu329_sensitivity import rotate_tip,replace_coordinates,TIP
from validate_ranking import coordinates
from report_glu329_sensitivity import assess


class Glu329SensitivityRules(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.protein=(ROOT/'tools/9BC2/redocking/protein_H.pdb').read_text()
        cls.local=[l for l in cls.protein.splitlines() if l.startswith('ATOM') and l[21]=='A' and int(l[22:26])==329]

    def test_observed_atoms_stay_fixed_including_CG(self):
        positions,tip=rotate_tip(self.local,[-66.,-66.54,-31.66])
        for line in self.local:
            name=line[12:16].strip()
            if name not in set(TIP)|{'HG2','HG3'}:np.testing.assert_allclose(positions[name],coordinates(line),atol=1e-9)
        self.assertGreater(np.linalg.norm(positions['CD']-coordinates(next(l for l in self.local if l[12:16].strip()=='CD'))),1.)

    def test_local_bonds_and_carboxylate_geometry_are_preserved(self):
        positions,tip=rotate_tip(self.local,[-66.88,82.55,3.35]);original={l[12:16].strip():coordinates(l) for l in self.local}
        for a,b in [('CG','CD'),('CD','OE1'),('CD','OE2'),('OE1','OE2'),('CG','HG2'),('CG','HG3'),('CD','HG2'),('HG2','HG3')]:
            self.assertAlmostEqual(np.linalg.norm(positions[a]-positions[b]),np.linalg.norm(original[a]-original[b]),places=8)

    def test_pdbqt_charges_types_and_other_coordinates_stay_identical(self):
        positions,tip=rotate_tip(self.local,[-66.,-66.54,-31.66]);source=(ROOT/'tools/9BC2/redocking/receptor_rigid.pdbqt').read_text()
        changed=replace_coordinates(source,positions,set(TIP));diff=[(a,b) for a,b in zip(source.splitlines(),changed.splitlines()) if a!=b]
        self.assertEqual({a[12:16].strip() for a,b in diff},set(TIP))
        self.assertTrue(all(a[:30]+a[54:]==b[:30]+b[54:] for a,b in diff))

    def test_baseline_reproduction_is_needed_before_specific_attribution(self):
        self.assertEqual(assess(3,[5,0],[5,0],True),'baseline_source_family_not_reproduced')
        self.assertEqual(assess(5,[5],[5],True),'no_native_qualified_alternative')
        self.assertEqual(assess(5,[2,5,5],[5,5,5],True),'baseline_leading_family_inconsistent')
        self.assertEqual(assess(5,[5,5],[5,5],False),'pose_quality_issue')

    def test_ranking_and_family_retention_are_distinct(self):
        self.assertEqual(assess(5,[5,4,5],[5,5,5],True),'family_retained_across_tested_tips')
        self.assertEqual(assess(5,[5,2,5],[5,4,5],True),'tip_dependent_ranking')
        self.assertEqual(assess(5,[5,2,5],[5,3,5],True),'tip_dependent_family_or_sampling')
        self.assertEqual(assess(5,[5,0,5],[5,0,5],True,[5,4,5]),'tip_dependent_ranking_beyond_top5')


if __name__=='__main__':unittest.main()
