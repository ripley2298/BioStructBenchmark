#!/usr/bin/env python3
"""DNA P-atom alignment + three reference frames on the real p456_02 pair.

Rewritten 2026-12-11 (doctrine-review hygiene): the original was a
print-only demo that wrote ``dna_p_alignment_test/`` into the repo root and
"passed" under pytest with zero assertions (it even returned early, silently,
when the data files were missing). Now asserted; outputs go to tmp_path.
"""

from pathlib import Path

import pytest

from biostructbenchmark.core.alignment import (
    align_dna_structures_with_phosphates,
    align_structures_with_structural_superimposition,
    create_dna_correspondence_map,
    export_comprehensive_alignment_report,
)
from biostructbenchmark.core.io import get_structure

DATA_DIR = Path(__file__).resolve().parent / "data"
OBSERVED = DATA_DIR / "proteins_pdb" / "p456_02_experimental.pdb"
PREDICTED = DATA_DIR / "proteins_cif" / "p456_02_predicted.cif"

# Measured on the shipped pair (2026-12-11): 44 DNA nucleotides,
# 44 P-atom pairs found through the correspondence.
EXPECTED_P_PAIRS = 44


@pytest.fixture(scope="module")
def structures():
    # Shipped test data: a missing file is a hard error, never a skip.
    assert OBSERVED.is_file(), f"missing shipped data: {OBSERVED}"
    assert PREDICTED.is_file(), f"missing shipped data: {PREDICTED}"
    return get_structure(OBSERVED), get_structure(PREDICTED)


def test_dna_correspondence_map(structures):
    observed, predicted = structures
    corr = create_dna_correspondence_map(observed, predicted)
    assert len(corr) == EXPECTED_P_PAIRS
    for obs_id, pred_id in corr.items():
        # Full-tuple keys: (chain_id, (het, resseq, icode)) — F6 contract.
        chain, (het, resseq, icode) = obs_id
        assert isinstance(chain, str) and chain
        assert isinstance(resseq, int)
        assert isinstance(icode, str)  # blank icode is ' ', never '' (F6)
        assert pred_id is not None


def test_phosphate_alignment(structures):
    observed, predicted = structures
    superimposer, p_rmsd, p_count, aligned = align_dna_structures_with_phosphates(
        observed, predicted
    )
    assert superimposer is not None
    assert p_count == EXPECTED_P_PAIRS
    # The raw (un-superposed) P-atom RMSD on the shipped pair measures
    # ~44.87 Å; the point of the call is the correspondence and transform,
    # not this number — assert only that it is a real measurement.
    assert p_rmsd > 0.0
    assert aligned is not None


def test_three_reference_frames_export(structures, tmp_path):
    observed, predicted = structures
    frames = {}
    for frame in ("global", "protein_centric", "dna_centric"):
        result = align_structures_with_structural_superimposition(
            observed, predicted, reference_frame=frame
        )
        assert result is not None
        assert 0.0 < result.overall_rmsd < 50.0
        frames[frame] = result
        export_comprehensive_alignment_report(result, tmp_path, f"{frame}_alignment")
        per_unit = tmp_path / f"{frame}_alignment_per_unit_rmsd.csv"
        assert per_unit.is_file() and per_unit.stat().st_size > 0

    # Both molecule classes must appear in the chain summaries.
    all_types = [str(c.molecule_types) for r in frames.values() for c in r.chain_rmsds]
    assert any("protein" in t for t in all_types)
    assert any("dna" in t.lower() for t in all_types)


if __name__ == "__main__":
    raise SystemExit(pytest.main([__file__, "-v"]))