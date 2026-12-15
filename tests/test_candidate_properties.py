"""Check structural identity and exclusion rules on deliberately different cases."""

import sys
from pathlib import Path

import pytest

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "scripts" / "screening"))
from candidate_properties import annotate_candidates


def test_identity_and_review_rules():
    smiles = ["OCC", "CCN", "NCC", "invalid", "CC.[Na+]",
              "C[C@@H](O)C(=O)O", "CC(O)C(=O)O", "C=CC(=O)N"]
    rows = [{"candidate_index": i, "generated_smiles": smi}
            for i, smi in enumerate(smiles, start=1)]
    checked = annotate_candidates(rows, ["CCO", "C[C@H](O)C(=O)O"])
    assert checked[0]["seed_match"] and not checked[0]["eligible"]
    assert checked[1]["eligible"]
    assert checked[2]["duplicate_of_candidate_index"] == 2
    assert not checked[2]["eligible"]
    assert checked[3]["exclusion_reason"] == "invalid_structure"
    assert checked[3]["molecular_weight"] is None
    assert checked[4]["eligible"]
    assert "multiple_fragments" in checked[4]["review_flags"]
    assert "charged" in checked[4]["review_flags"]
    assert checked[5]["eligible"]  # Opposite stereochemistry is retained.
    assert checked[6]["eligible"]
    assert checked[6]["unspecified_stereocenters"] == 1
    assert checked[7]["eligible"]  # Alerts do not automatically reject an electrophile.
    assert checked[7]["brenk_alerts"]


def test_invalid_seed_fails_instead_of_silently_losing_seed_matches():
    with pytest.raises(ValueError, match="Invalid seed"):
        annotate_candidates([], ["invalid"])
