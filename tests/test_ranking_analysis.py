"""Analytic scoring, restart, and structural-preservation checks."""
import sys
import tempfile
import unittest
import xml.etree.ElementTree as ET
from pathlib import Path

import numpy as np

ROOT=Path(__file__).resolve().parents[1]
sys.path.insert(0,str(ROOT/'scripts/docking'))
from analyze_ranking import GridTerms,zero_restart,input_score,write_pose,heavy_coordinates,validate_geometry
from run_redocking import analysis_context

PREP=ROOT/'tools/2Q3Z/redocking/diagnostics/amide_rigidified'
BENCH=ROOT/'tools/2Q3Z/redocking/diagnostics/benchmarks/2026-12-17_20-31-29.332281Z'


class RankingDiagnostics(unittest.TestCase):
    def test_map_interpolation_and_signed_charge_terms(self):
        with tempfile.TemporaryDirectory() as directory:
            folder=Path(directory);z,y,x=np.indices((3,3,3))
            for key,data in [('C',x+2*y+3*z),('e',np.full((3,3,3),2)),('d',np.full((3,3,3),4))]:
                text='GRID_PARAMETER_FILE test\nGRID_DATA_FILE test\nMACROMOLECULE test\nSPACING 1\nNELEMENTS 2 2 2\nCENTER 1 1 1\n'
                (folder/f'receptor_rigid.{key}.map').write_text(text+'\n'.join(map(str,data.ravel()))+'\n')
            terms=GridTerms(folder).terms([{'xyz':np.array([.5,1,1.5]),'type':'C','charge':-.5}])
            np.testing.assert_allclose(terms,[[7,-1,2]],atol=1e-10)

    def test_restart_has_exactly_one_unrandomized_zero_offset_genome(self):
        with tempfile.TemporaryDirectory() as directory:
            path=Path(directory)/'restart.xml';zero_restart(BENCH/'raw/seed_11.xml',path,19)
            root=ET.parse(path).getroot();runs=root.find('runs').findall('run')
            self.assertEqual(len(runs),1);self.assertEqual(root.findtext('run_requested'),'1')
            self.assertEqual(list(map(float,runs[0].findtext('dihe0').split())),[0.]*19)
            self.assertEqual(runs[0].findtext('ndihe'),'19')

    def test_input_score_is_separate_from_any_following_search_result(self):
        self.assertEqual(input_score('Estimated Free Energy of Binding = -20.24 kcal/mol\nEstimated Free Energy of Binding = -24.0 kcal/mol'),-20.24)
        with self.assertRaises(ValueError):input_score('No supplied input energy')

    def test_moved_anchor_is_rejected(self):
        context=analysis_context(PREP,{'ligand_heavy_atoms':46})
        template=PREP/'adduct_flex.pdbqt'
        from analyze_ranking import read_atoms
        xyz=np.array([a['xyz'] for a in read_atoms(template)]);xyz[0,0]+=.02
        with tempfile.TemporaryDirectory() as directory:
            path=Path(directory)/'moved.pdbqt';write_pose(template,xyz,path)
            with self.assertRaisesRegex(ValueError,'anchors'):validate_geometry(path,template,context)

    def test_exact_geometry_roundtrip_passes(self):
        context=analysis_context(PREP,{'ligand_heavy_atoms':46});template=PREP/'adduct_flex.pdbqt'
        np.testing.assert_allclose(validate_geometry(template,template,context),heavy_coordinates(template,context['native']))


if __name__=='__main__':unittest.main()
