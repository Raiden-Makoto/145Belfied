"""Preflight configuration, rigid-frame restoration, and packing recovery classification tests."""
import sys
import tomllib
import unittest
from pathlib import Path
import numpy as np

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / 'scripts/docking'))
from redock_refined_pair import rigid_fit
from report_packing_redocking import classify_packing


class PackingRedockingPreflight(unittest.TestCase):
    def test_config_matches_paired_budget_and_uses_fresh_disjoint_seeds(self):
        cfg = tomllib.loads((ROOT / 'runs/packing_redocking.toml').read_text())
        old = tomllib.loads((ROOT / 'runs/paired_redocking.toml').read_text())
        self.assertEqual(cfg['search_config'], old['search_config'])
        self.assertEqual(cfg['evaluation_config'], old['evaluation_config'])
        self.assertEqual(cfg['candidate_runs_per_seed'], old['candidate_runs_per_seed'])
        self.assertEqual(cfg['native_runs_per_seed'], old['native_runs_per_seed'])
        self.assertEqual(cfg['per_job_timeout_seconds'], old['per_job_timeout_seconds'])
        self.assertEqual(cfg['max_preparation_frame_error_angstrom'], old['max_preparation_frame_error_angstrom'])
        self.assertEqual(cfg['source_refinement'], 'runs/2026-12-12_03-20-53.983620Z/packing_refinement/2026-12-18_22-48-03.938994Z')
        self.assertEqual(cfg['output_base'], 'runs/2026-12-12_03-20-53.983620Z/packing_redocking')

        seeds = cfg['seeds']
        self.assertEqual(len(seeds), 5)
        self.assertEqual(len(set(seeds)), 5)
        prior = (
            set(tomllib.loads((ROOT / 'runs/redocking.toml').read_text())['seeds'])
            | set(tomllib.loads((ROOT / 'runs/shortlist_followup.toml').read_text())['seeds'])
            | set(tomllib.loads((ROOT / 'runs/ligand_ensemble.toml').read_text())['planned_docking']['seeds'])
            | set(tomllib.loads((ROOT / 'runs/glu329_sensitivity.toml').read_text())['seeds'])
            | set(old['seeds'])
        )
        self.assertFalse(set(seeds) & prior)

    def test_proper_rotation_restores_only_frame(self):
        xyz = np.array([[0., 0., 0.], [1., 0., 0.], [0., 2., 0.], [0., 0., 3.], [1., 2., 3.]])
        rotation = np.array([[0., -1., 0.], [1., 0., 0.], [0., 0., 1.]])
        moved = xyz @ rotation + [17., -23., 4.]
        recovered, translation, error = rigid_fit(moved, xyz)
        self.assertLess(error, 1e-10)
        self.assertAlmostEqual(np.linalg.det(recovered), 1.0)
        np.testing.assert_allclose(moved @ recovered + translation, xyz, atol=1e-12)
        np.testing.assert_allclose(
            np.linalg.norm(moved[:, None] - moved[None, :], axis=2),
            np.linalg.norm(xyz[:, None] - xyz[None, :], axis=2),
        )

    def test_reflection_cannot_be_hidden_as_frame_correction(self):
        xyz = np.array([[0., 0., 0.], [1., 0., 0.], [0., 2., 0.], [0., 0., 3.], [1., 2., 3.]])
        reflection = xyz * np.array([-1., 1., 1.])
        rotation, _, error = rigid_fit(reflection, xyz)
        self.assertAlmostEqual(np.linalg.det(rotation), 1.0)
        self.assertGreater(error, 0.1)

    def test_packing_classification_has_no_hydrogen_bond_requirement(self):
        self.assertEqual(classify_packing(5, 5, 5, 5), 'top_ranked_family_recovered')
        self.assertEqual(classify_packing(4, 5, 5, 4), 'top_ranked_family_recovered')
        self.assertEqual(classify_packing(4, 5, 5, 3), 'family_sampled_but_ranking_or_quality_sensitive')
        self.assertEqual(classify_packing(1, 4, 5, 1), 'family_sampled_but_ranking_or_quality_sensitive')
        self.assertEqual(classify_packing(0, 0, 4, 0), 'family_sampled_beyond_top_five')
        self.assertEqual(classify_packing(0, 0, 3, 0), 'family_recovery_inconsistent')


if __name__ == '__main__':
    unittest.main()
