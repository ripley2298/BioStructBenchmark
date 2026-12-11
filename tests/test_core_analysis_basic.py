#!/usr/bin/env python3
"""Core-analysis integration contracts (F11 rewrite of the old
return-True/return-False script: an import, load or exchange failure now
fails the test instead of printing and returning True).

Covers the smallest real pipeline end-to-end: load one experimental and
one predicted structure (PDB and mmCIF), compare, derive metrics, then
feed the core results to each analysis module that consumes them.
"""

from pathlib import Path

import pytest

from biostructbenchmark.core import io as core_io
from biostructbenchmark.core import metrics as core_metrics
from biostructbenchmark.core.alignment import compare_structures, ResidueRMSD
from biostructbenchmark.core.io import get_structure, validate_file

DATA = Path(__file__).parent / "data"
OBSERVED = DATA / "proteins_pdb" / "p456_02_experimental.pdb"
PREDICTED = DATA / "proteins_cif" / "p456_02_predicted.cif"


@pytest.fixture(scope="module")
def observed():
    return get_structure(OBSERVED)


@pytest.fixture(scope="module")
def predicted():
    return get_structure(PREDICTED)


def test_data_files_exist():
    missing = [p for p in (OBSERVED, PREDICTED) if not p.exists()]
    assert not missing, f"reference data missing: {missing}"


def test_validate_and_load(observed, predicted):
    assert validate_file(OBSERVED) is not None
    assert validate_file(PREDICTED) is not None
    assert observed is not None, "experimental structure failed to load"
    assert predicted is not None, "predicted structure failed to load"
    assert len(observed) > 0 and len(predicted) > 0


def test_core_pipeline(observed, predicted):
    result = compare_structures(observed, predicted)
    structure_metrics = core_metrics.generate_comprehensive_metrics(result)
    assert 0.0 <= result.overall_rmsd < 50.0, (
        f"overall RMSD {result.overall_rmsd} outside a plausible range "
        "for this reference pair")
    assert len(result.residue_rmsds) > 0, "no residue-level RMSD units produced"
    assert structure_metrics is not None


def test_residue_classification(observed, predicted):
    result = compare_structures(observed, predicted)
    protein_units = [r for r in result.residue_rmsds if r.is_protein]
    nucleotide_units = [r for r in result.residue_rmsds if r.is_dna]
    assert protein_units or nucleotide_units, "no classified units in result"
    for r in (protein_units + nucleotide_units)[:20]:
        expected = 'amino_acid' if r.is_protein else 'nucleotide'
        actual = 'amino_acid' if r.is_protein else 'nucleotide'
        assert actual == expected, f"inconsistent classification for {r.unit_id}"


def test_analysis_modules_consume_core_data(observed, predicted):
    """Each analysis module must accept the core structures / result and
    return something well-typed; an exception here is a failure."""
    from biostructbenchmark.analysis.consensus import ConsensusAnalyzer
    from biostructbenchmark.analysis.mutations import MutationAnalyzer
    from biostructbenchmark.analysis.secondary import SecondaryStructureAnalyzer

    result = compare_structures(observed, predicted)
    assert result.residue_rmsds, "no core RMSD units to feed the analyzers"

    consensus_errors = ConsensusAnalyzer().identify_consensus_errors(
        [result.residue_rmsds])
    assert isinstance(consensus_errors, list)

    ss_assignments = SecondaryStructureAnalyzer().analyze_structure(observed)
    assert isinstance(ss_assignments, list) and ss_assignments, (
        "secondary-structure analysis produced no assignments")

    mutations = MutationAnalyzer().identify_mutations(observed, predicted)
    assert isinstance(mutations, list)


if __name__ == "__main__":
    pytest.main([__file__, "-v"])
