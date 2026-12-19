"""Preflight config and neutral His335 receptor-preparation checks."""
import sys
import tempfile
import tomllib
import unittest
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / 'scripts/docking'))
from his335_sensitivity import prepare_his335_state


class His335Preflight(unittest.TestCase):
    def test_config_states_budget_and_disjoint_fresh_seeds(self):
        cfg = tomllib.loads((ROOT / 'runs/his335_sensitivity.toml').read_text())
        self.assertEqual(cfg['states'], ['HIP', 'HID', 'HIE'])
        self.assertEqual(cfg['candidate_runs_per_seed'], 50)
        self.assertEqual(cfg['native_runs_per_seed'], 50)
        seeds = cfg['seeds']
        self.assertEqual(len(seeds), 5)
        self.assertEqual(len(set(seeds)), 5)
        prior = (
            set(tomllib.loads((ROOT / 'runs/redocking.toml').read_text())['seeds'])
            | set(tomllib.loads((ROOT / 'runs/shortlist_followup.toml').read_text())['seeds'])
            | set(tomllib.loads((ROOT / 'runs/ligand_ensemble.toml').read_text())['planned_docking']['seeds'])
            | set(tomllib.loads((ROOT / 'runs/glu329_sensitivity.toml').read_text())['seeds'])
            | set(tomllib.loads((ROOT / 'runs/paired_redocking.toml').read_text())['seeds'])
            | set(tomllib.loads((ROOT / 'runs/packing_redocking.toml').read_text())['seeds'])
        )
        self.assertFalse(set(seeds) & prior)

    def test_prepare_hid_preserves_non_a335_and_heavy_coords_with_na_ne2(self):
        base = ROOT / 'tools/9BC2/redocking'
        with tempfile.TemporaryDirectory() as td:
            audit = prepare_his335_state(Path(td) / 'HID', base, 'HID')
            self.assertEqual(audit['template'], 'HID')
            self.assertEqual(audit['formal_charge'], 0)
            self.assertTrue(audit['non_A335_atoms_identical'])
            self.assertEqual(audit['A335_heavy_max_diff_A'], 0.0)
            types = {a['name']: a['type'] for a in audit['A335_atoms']}
            self.assertEqual(types['ND1'], 'N')
            self.assertEqual(types['NE2'], 'NA')
            self.assertIn('HD1', types)
            self.assertNotIn('HE2', types)


if __name__ == '__main__':
    unittest.main()
