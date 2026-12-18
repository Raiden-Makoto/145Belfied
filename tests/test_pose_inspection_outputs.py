"""Check inspection evidence against original pose coordinates and source atom identities."""
import csv
import hashlib
import json
import re
import sys
import unittest
from pathlib import Path

import numpy as np
from rdkit import Chem

ROOT=Path(__file__).resolve().parents[1]
sys.path.insert(0,str(ROOT/'scripts/docking'))
from analyze_ranking import read_atoms


class InspectionEvidence(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.docking_dir=ROOT/'runs/2026-12-12_03-20-53.983620Z/docking/2026-12-18_02-29-24.736389Z'
        cls.out=sorted(cls.docking_dir.glob('inspection/*/inspection.json'))[-1].parent
        cls.state=json.loads((cls.out/'inspection.json').read_text())
        cls.shortlist=json.loads((cls.out/'shortlist.json').read_text())

    def test_scope_provenance_and_original_docking_unchanged(self):
        s=self.state
        self.assertEqual((len(s['products']),s['pose_count'],s['cluster_representatives']),(19,101,28))
        self.assertEqual(sum(p['is_seed_top1'] for p in s['poses']),95)
        self.assertFalse(s['new_docking_performed'])
        self.assertEqual(len(json.loads((self.docking_dir/'docking.json').read_text())['executions']),95)
        for relative,h in s['input_sha256'].items():
            self.assertEqual(hashlib.sha256((ROOT/relative).read_bytes()).hexdigest(),h)
        for relative,h in s['output_sha256'].items():
            self.assertEqual(hashlib.sha256((self.out/relative).read_bytes()).hexdigest(),h)

    def test_geometric_bond_distances_match_original_saved_poses(self):
        receptor={(a['residue'].replace(' ',''),a['name']):a['xyz']
                  for a in read_atoms(ROOT/'tools/9BC2/redocking/receptor_rigid.pdbqt')}
        cache={}
        with (self.out/'hydrogen_bond_candidates.csv').open() as handle:rows=list(csv.DictReader(handle))
        self.assertEqual(len(rows),90)
        for r in rows:
            product,seed,index=re.fullmatch(r'(.+)__seed_(\d+)_pose_(\d+)',r['pose_id']).groups()
            key=(product,seed)
            if key not in cache:
                cache[key]={int(m.GetProp('pose_index')):m for m in Chem.SDMolSupplier(str(self.docking_dir/product/'poses'/f'seed_{seed}_top5.sdf'))}
            mol=cache[key][int(index)]
            ligand_xyz=mol.GetConformer().GetPositions()[int(r['ligand_atom_index'])]
            actual=np.linalg.norm(ligand_xyz-receptor[(r['receptor_residue'],r['receptor_atom'])])
            self.assertAlmostEqual(actual,float(r['donor_acceptor_distance_angstrom']),places=3)
            self.assertLessEqual(actual,3.501)
            self.assertGreaterEqual(float(r['angle_degrees']),120)
            self.assertLessEqual(float(r['hydrogen_acceptor_distance_angstrom']),2.6)

    def test_rebuilt_atom_contacts_are_specific_not_residue_labels(self):
        with (ROOT/'tools/9BC2/redocking/repair_atoms.csv').open() as h:
            repaired={('A'+r['residue'],r['atom']) for r in csv.DictReader(h)}
        with (self.out/'contacts.csv').open() as h:rows=list(csv.DictReader(h))
        for r in rows:
            actual=(r['receptor_residue'],r['receptor_atom']) in repaired
            self.assertEqual(r['receptor_origin']=='template_repaired',actual)
        p12=next(p for p in self.state['products'] if p['product_id']=='candidate_012_site_01_stereo_02')
        self.assertEqual(p12['top1_seeds_contacting_rebuilt_atoms'],0)

    def test_shortlist_retains_stereo_and_duplicate_provenance_without_launching(self):
        s=self.shortlist
        self.assertEqual((s['unique_products'],s['variant_records']),(6,8))
        self.assertEqual(s['candidate_ids'],[6,12,39,53])
        self.assertFalse(s['followup_started'])
        self.assertFalse(s['new_docking_performed'])
        products={p['product_id']:p for p in self.state['products']}
        for p in s['shortlist']:
            inspected=products[p['product_id']]
            self.assertEqual(inspected['best_cluster_top1_seeds'],5)
            self.assertEqual(inspected['top1_seeds_contacting_rebuilt_atoms'],0)
            self.assertEqual(inspected['top1_seeds_contacting_modified_observed_atoms'],0)
        for cid in (6,12,53):
            self.assertEqual(sum(any(a['candidate_index']==cid for a in p['aliases']) for p in s['shortlist']),2)


if __name__=='__main__':unittest.main()
