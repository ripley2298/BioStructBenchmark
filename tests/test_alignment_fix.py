#!/usr/bin/env python3
"""
Quick test to verify basic alignment functionality is working.

Rewritten per doctrine review 2026-12-10 (finding F11): data paths are
file-relative (the old cwd-relative 'tests/data/...' silently skipped when
pytest ran from anywhere else), and the try/except -> pytest.skip around
the operation under test is gone — an alignment that raises is a failure,
not a skip.
"""

from pathlib import Path

from biostructbenchmark.core.alignment import compare_structures
from biostructbenchmark.core.io import get_structure

DATA_DIR = Path(__file__).resolve().parent / 'data'


def test_alignment_basic_functionality():
    """Test that basic alignment functionality works on the shipped data."""
    exp_path = DATA_DIR / 'proteins_pdb' / 'p456_02_experimental.pdb'
    pred_path = DATA_DIR / 'proteins_cif' / 'p456_02_predicted.cif'
    assert exp_path.exists(), f"test data missing: {exp_path}"
    assert pred_path.exists(), f"test data missing: {pred_path}"

    exp_structure = get_structure(exp_path)
    pred_structure = get_structure(pred_path)
    assert exp_structure is not None, f"could not parse {exp_path}"
    assert pred_structure is not None, f"could not parse {pred_path}"

    result = compare_structures(exp_structure, pred_structure)

    # Check that we get reasonable results
    assert result is not None, "compare_structures returned no result"
    assert result.overall_rmsd > 0, "RMSD should be positive"
    assert result.overall_rmsd < 50, "RMSD should be reasonable (< 50 Å)"
    assert result.aligned_atom_count > 0, "Should align some atoms"


if __name__ == "__main__":
    test_alignment_basic_functionality()