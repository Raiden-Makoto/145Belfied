"""Check the actual paired experiment, frozen source and native-qualified scope."""
import csv
import json
import math
import sys
import unittest
from collections import Counter
from pathlib import Path
from rdkit import Chem

ROOT=Path(__file__).resolve().parents[1];sys.path.insert(0,str(ROOT/'scripts/docking'))
from dock_candidates import verify_hashes,sha
from prepare_candidate_adducts import plain_smiles


class Glu329SensitivityOutputs(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.output_dir=ROOT/'runs/2026-12-12_03-20-53.983620Z/receptor_sensitivity/2026-12-18_16-53-07.740123Z'
        cls.state=json.loads((cls.output_dir/'experiment.json').read_text());cls.analysis=json.loads((cls.output_dir/'analysis.json').read_text())

    def test_only_native_qualified_receptors_receive_candidates(self):
        state=self.state;passed={v['variant_id'] for v in state['variants'] if v['native_status']=='passed'}
        native=[e for e in state['executions'] if e['role']=='native_reference_control'];candidate=[e for e in state['executions'] if e['role']=='candidate']
        self.assertEqual(len(native),15);self.assertEqual(sum(e['runs'] for e in native),750)
        self.assertEqual({e['variant_id'] for e in candidate},passed);self.assertEqual(len(candidate),30*len(passed))
        self.assertEqual(sum(e['runs'] for e in candidate),600*len(passed));self.assertEqual(len({e['job_id'] for e in state['executions']}),len(state['executions']))
        for v in state['variants']:
            self.assertEqual(len(v['native_results']),5)
            self.assertEqual(v['native_status']=='passed',sum(r['passed'] for r in v['native_results'])>=4)
            self.assertTrue(all(r['poses']==50 for r in v['native_results']))

    def test_same_geometries_and_seed_blocks_under_each_receptor(self):
        state=self.state;seeds=set(state['configuration']['seeds']);self.assertEqual(len(seeds),5)
        self.assertFalse(seeds&{607,709,809,907,1009})
        members=state['members'];self.assertEqual(len(members),6)
        for product in state['products']:
            pair=[m for m in members if m['canonical_product_id']==product['product_id']]
            self.assertEqual(len(pair),2);self.assertEqual(len({m['assignment_id'] for m in pair}),1)
            self.assertEqual({m['member_id'].split('__')[-1] for m in pair},{'core_01','core_02'})
        for v in state['variants']:
            if v['native_status']!='passed':continue
            rows=[e for e in state['executions'] if e['variant_id']==v['variant_id'] and e['role']=='candidate']
            for member in members:self.assertEqual({e['seed'] for e in rows if e['member_id']==member['member_id']},seeds)
            self.assertTrue(all(e['runs']==20 for e in rows))

    def test_only_missing_tip_coordinates_changed_in_actual_receptor_files(self):
        base=ROOT/'tools/9BC2/redocking';original=(base/'receptor_rigid.pdbqt').read_text().splitlines()
        for v in self.state['variants'][1:]:
            prep=ROOT/v['preparation_dir'];new=(prep/'receptor_rigid.pdbqt').read_text().splitlines()
            self.assertEqual(len(original),len(new));changed=[(a,b) for a,b in zip(original,new) if a!=b]
            self.assertEqual({a[12:16].strip() for a,b in changed},{'CD','OE1','OE2'})
            self.assertTrue(all(a[17:26]=='GLU A 329' and a[:30]+a[54:]==b[:30]+b[54:] for a,b in changed))
            self.assertEqual((prep/'grids/receptor_rigid.gpf').read_bytes(),(base/'grids/receptor_rigid.gpf').read_bytes())
            self.assertNotEqual(sha(prep/'grids/receptor_rigid.C.map'),sha(base/'grids/receptor_rigid.C.map'))

    def test_protein_H_change_scope_and_local_nonbonded_geometry(self):
        original=(ROOT/'tools/9BC2/redocking/protein_H.pdb').read_text().splitlines()
        radii={'CD':1.7,'OE1':1.55,'OE2':1.55,'N':1.6,'CA':1.7,'C':1.7,'O':1.55}
        for variant in self.state['variants'][1:]:
            lines=(ROOT/variant['preparation_dir']/'protein_H.pdb').read_text().splitlines()
            self.assertEqual(len(lines),len(original))
            changed=[(a,b) for a,b in zip(original,lines) if a!=b]
            self.assertEqual({a[12:16].strip() for a,b in changed},{'CD','OE1','OE2','HG2','HG3'})
            self.assertTrue(all(a[17:26]=='GLU A 329' and a[:30]+a[54:]==b[:30]+b[54:] for a,b in changed))
            xyz={l[12:16].strip():tuple(float(l[k:k+8]) for k in (30,38,46)) for l in lines if l.startswith('ATOM') and l[21]=='A' and int(l[22:26])==329}
            for tip in ('CD','OE1','OE2'):
                for backbone in ('N','CA','C','O'):
                    if (tip,backbone)==('CD','CA'):continue  # Three-bond neighbor, excluded from this nonbonded check.
                    self.assertLessEqual(radii[tip]+radii[backbone]-math.dist(xyz[tip],xyz[backbone]),1.)

    def test_all_input_raw_and_scientific_hashes_and_gpu_device(self):
        verify_hashes(self.state['input_sha256']);verify_hashes(self.analysis['input_sha256'])
        verify_hashes({str((self.output_dir/p).relative_to(ROOT)):h for p,h in self.state['output_sha256'].items()})
        variants={v['variant_id']:v for v in self.state['variants']}
        for e in self.state['executions']:
            self.assertEqual(e['exit_code'],0)
            self.assertIn('--ffile '+variants[e['variant_id']]['preparation_dir']+'/grids/receptor_rigid.maps.fld',e['command'])
            verify_hashes({str((self.output_dir/p).relative_to(ROOT)):h for p,h in e['raw_sha256'].items()})
            log=self.output_dir/'variants'/e['variant_id']/e['member_id']/'raw'/f"seed_{e['seed']}.log"
            self.assertIn('Apple M3 Pro',log.read_text())

    def test_full_pose_scope_and_exported_product_identity(self):
        with (self.output_dir/'pose_metrics.csv').open() as handle:rows=list(csv.DictReader(handle))
        expected=600*sum(v['native_status']=='passed' for v in self.state['variants']);self.assertEqual(len(rows),expected)
        self.assertEqual(self.analysis['candidate_poses'],expected)
        self.assertEqual(sum(r['chemistry_geometry_valid']=='True' for r in rows),self.analysis['valid_candidate_poses'])
        products={p['product_id']:p for p in self.state['products']}
        exported=list((self.output_dir/'poses').glob('*.sdf'))
        self.assertEqual(len(exported),9*sum(v['native_status']=='passed' for v in self.state['variants']))
        for path in exported:
            poses=list(Chem.SDMolSupplier(str(path)));self.assertGreaterEqual(len(poses),5)
            for pose in poses:
                product=products[pose.GetProp('product_id')]
                self.assertEqual(plain_smiles(pose),product['canonical_product_smiles'])
                self.assertEqual(json.loads(pose.GetProp('candidate_aliases')),product['aliases'])
        self.assertFalse(self.analysis['new_docking_performed_by_report'])


if __name__=='__main__':unittest.main()
