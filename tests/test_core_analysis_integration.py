#!/usr/bin/env python3
"""Core -> analysis integration on the real p456_02 pair: B-factor,
secondary-structure, consensus and mutation analyzers plus CSV exports.

Rewritten 2026-12-11 (doctrine-review hygiene): the original was a
print-only script whose per-stage ``try/except`` swallowed every failure and
returned True/False, writing ``test_core_analysis_outputs/`` into the repo
root; pytest scored it green with zero assertions. Now asserted; outputs go
to tmp_path.
"""

from pathlib import Path

import pandas as pd
import pytest

from biostructbenchmark.analysis import (
    BFactorAnalyzer,
    ConsensusAnalyzer,
    MutationAnalyzer,
    SecondaryStructureAnalyzer,
)
from biostructbenchmark.analysis.bfactor import BFactorComparison
from biostructbenchmark.core.alignment import compare_structures
from biostructbenchmark.core.io import get_structure

DATA_DIR = Path(__file__).resolve().parent / "data"
OBSERVED = DATA_DIR / "proteins_pdb" / "p456_02_experimental.pdb"
PREDICTED = DATA_DIR / "proteins_cif" / "p456_02_predicted.cif"

# Measured on the shipped pair (2026-12-11): 339 aligned units.
EXPECTED_UNITS = 339


@pytest.fixture(scope="module")
def structures():
    # Shipped test data: a missing file is a hard error, never a skip.
    assert OBSERVED.is_file(), f"missing shipped data: {OBSERVED}"
    assert PREDICTED.is_file(), f"missing shipped data: {PREDICTED}"
    return get_structure(OBSERVED), get_structure(PREDICTED)


def test_bfactor_analysis(structures):
    observed, predicted = structures
    analyzer = BFactorAnalyzer()
    comparisons = analyzer.analyze_structures(observed, predicted)
    assert len(comparisons) == EXPECTED_UNITS
    assert all(isinstance(c, BFactorComparison) for c in comparisons)

    stats = analyzer.calculate_statistics(comparisons)
    assert stats.n_compared == EXPECTED_UNITS
    assert -1.0 <= stats.correlation <= 1.0

    df = analyzer.to_dataframe(comparisons)
    assert len(df) == EXPECTED_UNITS
    for col in ("experimental_bfactor", "predicted_confidence", "difference"):
        assert col in df.columns


def test_secondary_structure_analysis(structures):
    observed, predicted = structures
    analyzer = SecondaryStructureAnalyzer()
    obs_ss = analyzer.analyze_structure(observed)
    pred_ss = analyzer.analyze_structure(predicted)
    assert len(obs_ss) > 0
    assert len(pred_ss) > 0

    comparison = analyzer.compare_structures(obs_ss, pred_ss)
    assert 0.0 <= comparison["accuracy"] <= 1.0
    assert comparison["total"] > 0

    df = analyzer.comparison_to_dataframe(comparison)
    assert len(df) > 0


def test_consensus_analysis(structures):
    observed, predicted = structures
    result = compare_structures(observed, predicted)
    analyzer = ConsensusAnalyzer()
    # Two identical datasets: every unit participates; the analyzer's
    # disagreement semantics are its own — pin the contract, not a magic
    # count we cannot justify from the algorithm.
    errors = analyzer.identify_consensus_errors([result.residue_rmsds,
                                                 result.residue_rmsds])
    assert isinstance(errors, list)
    for err in errors:
        assert isinstance(err.position, str) and err.position
        assert err.mean_rmsd >= 0.0

    df = analyzer.to_dataframe(errors)
    assert len(df) == len(errors)


def test_mutation_analysis(structures):
    observed, predicted = structures
    analyzer = MutationAnalyzer()
    mutations = analyzer.identify_mutations(observed, predicted)
    # The shipped pair is the same construct (experimental PDB vs predicted
    # CIF of p456_02): measured 0 sequence mutations (2026-12-11).
    assert mutations == []


def test_exports_land_in_tmp_path(structures, tmp_path):
    observed, predicted = structures
    analyzer = BFactorAnalyzer()
    comparisons = analyzer.analyze_structures(observed, predicted)
    bfactor_csv = tmp_path / "bfactor_analysis.csv"
    analyzer.to_dataframe(comparisons).to_csv(bfactor_csv, index=False)
    assert bfactor_csv.is_file()
    assert len(pd.read_csv(bfactor_csv)) == EXPECTED_UNITS

    ss_analyzer = SecondaryStructureAnalyzer()
    comparison = ss_analyzer.compare_structures(
        ss_analyzer.analyze_structure(observed),
        ss_analyzer.analyze_structure(predicted),
    )
    ss_csv = tmp_path / "secondary_structure_comparison.csv"
    ss_analyzer.comparison_to_dataframe(comparison).to_csv(ss_csv, index=False)
    assert ss_csv.is_file()
    assert ss_csv.stat().st_size > 0


if __name__ == "__main__":
    raise SystemExit(pytest.main([__file__, "-v"]))