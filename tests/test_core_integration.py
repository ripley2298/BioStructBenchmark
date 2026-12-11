#!/usr/bin/env python3
"""Integration test: io -> alignment -> metrics -> exports on the real
p456_02 experimental/predicted pair shipped in tests/data.

Rewritten 2026-12-11 (doctrine-review hygiene, F11 pattern): the original
was a print-only script that returned True/False and wrote a
``test_core_outputs/`` directory into the repo root; pytest scored it as
passing with zero assertions. Now every step is asserted and all outputs
go to tmp_path.
"""

from pathlib import Path

import pandas as pd
import pytest

from biostructbenchmark.core.alignment import (
    align_structures_three_frames,
    compare_structures,
    export_comprehensive_alignment_report,
    export_residue_rmsd_csv,
)
from biostructbenchmark.core.io import get_structure, validate_file
from biostructbenchmark.core.metrics import (
    export_metrics_csv,
    generate_comprehensive_metrics,
)

DATA_DIR = Path(__file__).resolve().parent / "data"
OBSERVED = DATA_DIR / "proteins_pdb" / "p456_02_experimental.pdb"
PREDICTED = DATA_DIR / "proteins_cif" / "p456_02_predicted.cif"

# Measured on the shipped pair (2026-12-11): 295 protein residues +
# 44 DNA nucleotides matched = 339 aligned units / backbone atoms.
EXPECTED_UNITS = 339


@pytest.fixture(scope="module")
def structures():
    # Shipped test data: a missing file is a hard error, never a skip.
    assert OBSERVED.is_file(), f"missing shipped data: {OBSERVED}"
    assert PREDICTED.is_file(), f"missing shipped data: {PREDICTED}"
    return get_structure(OBSERVED), get_structure(PREDICTED)


def test_validate_file_accepts_shipped_data():
    assert validate_file(OBSERVED) is True
    assert validate_file(PREDICTED) is True


def test_load_structures(structures):
    observed, predicted = structures
    assert observed is not None
    assert predicted is not None
    # Structure has no get_chains; iterate models (F11 lesson).
    obs_chains = [c for m in observed for c in m]
    pred_chains = [c for m in predicted for c in m]
    assert len(obs_chains) >= 1
    assert len(pred_chains) >= 1
    assert all(isinstance(c.id, str) and c.id for c in obs_chains + pred_chains)


def test_compare_structures_pipeline(structures):
    observed, predicted = structures
    result = compare_structures(observed, predicted)
    assert result is not None
    assert 0.0 < result.overall_rmsd < 50.0
    assert result.aligned_atom_count == EXPECTED_UNITS
    assert len(result.residue_rmsds) == EXPECTED_UNITS
    assert len(result.chain_rmsds) >= 1


def test_three_frames(structures):
    observed, predicted = structures
    frames = align_structures_three_frames(observed, predicted)
    assert set(frames) == {"global", "protein_centric", "dna_centric"}
    for result in frames.values():
        assert result is not None
        assert 0.0 < result.overall_rmsd < 50.0


def test_comprehensive_metrics(structures):
    observed, predicted = structures
    result = compare_structures(observed, predicted)
    metrics = generate_comprehensive_metrics(result)
    assert metrics.overall_rmsd == pytest.approx(result.overall_rmsd)
    assert metrics.protein_rmsd is not None and metrics.protein_rmsd > 0.0
    assert metrics.dna_rmsd is not None and metrics.dna_rmsd > 0.0
    assert metrics.error_components.translation_error >= 0.0
    assert metrics.error_components.rotation_angle >= 0.0
    # Top/bottom-5 identified on this 339-unit pair (measured).
    assert len(metrics.best_residues) == 5
    assert len(metrics.worst_residues) == 5


def test_exports(structures, tmp_path):
    observed, predicted = structures
    result = compare_structures(observed, predicted)
    metrics = generate_comprehensive_metrics(result)

    export_comprehensive_alignment_report(result, tmp_path, "integration_test")
    unit_csv = tmp_path / "integration_test_per_unit_rmsd.csv"
    chain_csv = tmp_path / "integration_test_per_chain_rmsd.csv"
    assert unit_csv.is_file() and chain_csv.is_file()
    unit_df = pd.read_csv(unit_csv)
    assert len(unit_df) == EXPECTED_UNITS
    assert "unit_class" in unit_df.columns

    residue_csv = tmp_path / "integration_test_residue_rmsds.csv"
    export_residue_rmsd_csv(result.residue_rmsds, str(residue_csv))
    assert residue_csv.is_file()
    residue_df = pd.read_csv(residue_csv)
    assert len(residue_df) == EXPECTED_UNITS
    for col in ("unit_id", "unit_class", "all_atom_rmsd"):
        assert col in residue_df.columns

    metrics_csv = tmp_path / "integration_test_metrics.csv"
    export_metrics_csv(metrics, str(metrics_csv))
    assert metrics_csv.is_file()
    assert metrics_csv.stat().st_size > 0


if __name__ == "__main__":
    raise SystemExit(pytest.main([__file__, "-v"]))