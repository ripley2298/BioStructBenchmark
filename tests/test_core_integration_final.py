#!/usr/bin/env python3
"""
Final Core Integration Test for BioStructBenchmark
Tests the core pipeline (io -> alignment -> metrics -> multi-frame -> exports).

Rewritten per doctrine review 2026-12-10 (finding F11): the old version
wrapped everything in try/except and returned True/False, which pytest
ignores — it could never fail, and its "verification" of the per-chain RMSD
fix only printed a warning. Now every claim is an assertion, output goes to
tmp_path (no test_final_integration_outputs/ litter in the repo), and data
paths are file-relative.
"""

from pathlib import Path

DATA_DIR = Path(__file__).resolve().parent / 'data'

NUCLEOTIDE_RESNAMES = {'DA', 'DT', 'DG', 'DC'}


def test_integration_pipeline(tmp_path):
    """Full core pipeline on the shipped test pair, with real assertions."""
    from biostructbenchmark.core.io import get_structure
    from biostructbenchmark.core.alignment import (
        compare_structures,
        align_structures_three_frames,
        export_comprehensive_alignment_report,
        export_residue_rmsd_csv,
    )
    from biostructbenchmark.core.metrics import (
        generate_comprehensive_metrics,
        export_metrics_csv,
    )

    observed_file = DATA_DIR / 'proteins_pdb' / 'p456_02_experimental.pdb'
    predicted_file = DATA_DIR / 'proteins_cif' / 'p456_02_predicted.cif'
    assert observed_file.exists(), f"test data missing: {observed_file}"
    assert predicted_file.exists(), f"test data missing: {predicted_file}"

    # 1. File I/O
    observed = get_structure(observed_file)
    predicted = get_structure(predicted_file)
    assert observed is not None, f"could not parse {observed_file}"
    assert predicted is not None, f"could not parse {predicted_file}"

    # 2. Structure alignment
    result = compare_structures(observed, predicted)
    assert result is not None
    assert result.overall_rmsd > 0

    # 3. Comprehensive metrics (the pipeline this test exists to verify)
    metrics = generate_comprehensive_metrics(result)
    assert metrics.overall_rmsd == result.overall_rmsd
    assert metrics.residue_error_stats, "residue statistics should be populated"
    # The test pair is a protein-DNA complex: both molecule RMSDs must be
    # measured (not None, which would mean one population was empty).
    assert metrics.protein_rmsd is not None and metrics.protein_rmsd >= 0
    assert metrics.dna_rmsd is not None and metrics.dna_rmsd >= 0

    # 4. Multi-frame analysis: all three reference frames
    frames = align_structures_three_frames(observed, predicted)
    assert {'global', 'protein_centric', 'dna_centric'} <= set(frames)
    for key, frame in frames.items():
        assert frame.overall_rmsd >= 0, f"negative RMSD in frame {key}"

    # 5. Nomenclature: protein residues and DNA bases both present and tagged
    protein_units = [r for r in result.residue_rmsds if r.is_protein]
    dna_units = [r for r in result.residue_rmsds if r.is_dna]
    assert protein_units, "expected protein residues in the alignment"
    assert dna_units, "expected DNA bases in the alignment"
    assert all(r.molecule_type == 'protein' for r in protein_units)
    assert all(r.molecule_type == 'dna' for r in dna_units)

    # 6. Exports write real, non-empty files
    export_comprehensive_alignment_report(result, tmp_path, 'final_test')
    unit_csv = tmp_path / 'final_test_per_unit_rmsd.csv'
    chain_csv = tmp_path / 'final_test_per_chain_rmsd.csv'
    assert unit_csv.exists() and unit_csv.stat().st_size > 0
    assert chain_csv.exists() and chain_csv.stat().st_size > 0

    residue_csv = tmp_path / 'final_test_residue_rmsds.csv'
    export_residue_rmsd_csv(result.residue_rmsds, str(residue_csv))
    assert residue_csv.exists() and residue_csv.stat().st_size > 0

    metrics_csv = tmp_path / 'final_test_metrics.csv'
    export_metrics_csv(metrics, str(metrics_csv))
    assert metrics_csv.exists() and metrics_csv.stat().st_size > 0

    # Nomenclature verified in the exported CSV (was print-only before)
    header = unit_csv.read_text().splitlines()[0]
    body = unit_csv.read_text()
    assert 'unit_class' in header
    assert 'amino_acid' in body and 'nucleotide' in body

    # 7. Per-chain RMSD sanity — the regression this test was written for
    # produced ~15x ratios. Asserted now, not printed as a warning.
    assert result.chain_rmsds, "per-chain RMSDs should be populated"
    max_ratio = max(chain.rmsd / result.overall_rmsd for chain in result.chain_rmsds)
    assert max_ratio < 3.0, (
        f"per-chain RMSD regression: max chain/overall ratio {max_ratio:.2f}x"
    )

    # 8. Chain composition of the observed structure: protein and DNA chains
    # are distinguishable (what downstream analysis modules rely on).
    model = observed[0]
    protein_chains = [c for c in model
                      if any(r.get_resname().strip() not in NUCLEOTIDE_RESNAMES
                             for r in c.get_residues())]
    dna_chains = [c for c in model
                  if any(r.get_resname().strip() in NUCLEOTIDE_RESNAMES
                         for r in c.get_residues())]
    assert protein_chains, "expected at least one protein chain"
    assert dna_chains, "expected at least one DNA chain"


if __name__ == '__main__':
    import sys
    import tempfile
    with tempfile.TemporaryDirectory() as td:
        test_integration_pipeline(Path(td))
    print("integration pipeline OK")
    sys.exit(0)