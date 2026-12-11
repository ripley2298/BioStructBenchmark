#!/usr/bin/env python3
"""PCA integration: seeded SYNTHETIC perturbations of the real p456_02
residue-RMSD profile through PCAAnalyzer, its exports/report, and the
PCAVisualizer seaborn guard.

Rewritten 2026-12-11 (doctrine-review hygiene): the original was a
print-only script that wrote ``test_pca_outputs/`` into the repo root and
passed pytest with zero assertions. The perturbed profiles are seeded and
labelled synthetic — they are not additional structures. Outputs go to
tmp_path. Requires scikit-learn (the optional 'pca' extra, which the
'test' extra now pulls in).
"""

import matplotlib

matplotlib.use("Agg")  # headless test runs

from pathlib import Path  # noqa: E402

import numpy as np  # noqa: E402
import pytest  # noqa: E402

from biostructbenchmark.analysis import PCAAnalyzer  # noqa: E402
from biostructbenchmark.core.alignment import (  # noqa: E402
    ResidueRMSD,
    compare_structures,
)
from biostructbenchmark.core.io import get_structure  # noqa: E402

DATA_DIR = Path(__file__).resolve().parent / "data"
OBSERVED = DATA_DIR / "proteins_pdb" / "p456_02_experimental.pdb"
PREDICTED = DATA_DIR / "proteins_cif" / "p456_02_predicted.cif"

# Measured on the shipped pair (2026-12-11): 339 aligned units.
EXPECTED_UNITS = 339
N_COMPARISONS = 6  # 1 real profile + 5 seeded synthetic perturbations


def _perturbed(profile, rng):
    """Seeded synthetic perturbation of a real residue-RMSD profile."""
    out = []
    for x in profile:
        factor = 0.5 + rng.normal(0.0, 0.2)
        out.append(ResidueRMSD(
            residue_id=x.residue_id,
            residue_type=x.residue_type,
            chain_id=x.chain_id,
            position=x.position,
            rmsd=max(0.1, x.rmsd * factor),
            atom_count=x.atom_count,
            molecule_type=x.molecule_type,
            backbone_rmsd=x.backbone_rmsd,
            backbone_atom_count=x.backbone_atom_count,
            dna_atoms=x.dna_atoms,
        ))
    return out


@pytest.fixture(scope="module")
def pca_setup():
    assert OBSERVED.is_file(), f"missing shipped data: {OBSERVED}"
    assert PREDICTED.is_file(), f"missing shipped data: {PREDICTED}"
    observed = get_structure(OBSERVED)
    predicted = get_structure(PREDICTED)
    base = compare_structures(observed, predicted)
    analyzer = PCAAnalyzer(outlier_threshold=1.5)
    analyzer.add_structure_comparison("original", base.residue_rmsds)
    rng = np.random.default_rng(42)  # seeded: reproducible synthetic data
    for i in range(1, N_COMPARISONS):
        analyzer.add_structure_comparison(
            f"structure_{i}", _perturbed(base.residue_rmsds, rng)
        )
    return analyzer


def _structure_pca(analyzer):
    return analyzer.perform_structure_pca(variance_threshold=0.90)


def test_structure_pca(pca_setup):
    assert len(pca_setup.structure_data) == N_COMPARISONS
    result = _structure_pca(pca_setup)
    assert len(result.explained_variance_ratio) >= 2
    assert float(np.sum(result.explained_variance_ratio)) <= 1.0 + 1e-9
    # The 0.90 variance threshold must be honoured by the retained
    # components (measured cumulative: ~0.96 on this seeded set).
    assert result.cumulative_variance[-1] >= 0.90 - 1e-9


def test_structure_outliers(pca_setup):
    result = _structure_pca(pca_setup)
    outliers = pca_setup.identify_structure_outliers(result)
    assert len(outliers) == N_COMPARISONS  # every comparison is scored
    for o in outliers:
        assert o.outlier_type in {"normal", "moderate", "extreme"}
        assert float(o.outlier_score) >= 0.0


def test_residue_pca(pca_setup):
    residue_result, mapping = pca_setup.perform_residue_pca(min_structures=2)
    assert len(mapping) == EXPECTED_UNITS  # one entry per aligned unit
    assert len(residue_result.explained_variance_ratio) >= 1
    outliers = pca_setup.identify_residue_outliers(
        residue_result, mapping, rmsd_threshold=2.0
    )
    assert isinstance(outliers, list)
    for r in outliers:
        assert isinstance(r.outlier_severity, str) and r.outlier_severity
        assert float(r.rmsd_value) >= 0.0


def test_exports_and_report(pca_setup, tmp_path):
    result = _structure_pca(pca_setup)
    outliers = pca_setup.identify_structure_outliers(result)

    exports = pca_setup.export_results(result, outliers, tmp_path, "structure_pca")
    assert set(exports) == {"summary", "scores", "loadings", "outliers"}
    for path in exports.values():
        assert path.is_file() and path.stat().st_size > 0

    report = tmp_path / "pca_analysis_report.txt"
    pca_setup.generate_analysis_report(result, outliers, report)
    assert report.is_file() and report.stat().st_size > 0


def test_visualizer_seaborn_guard(pca_setup, tmp_path):
    from biostructbenchmark.visualization import PCAVisualizer

    result = _structure_pca(pca_setup)
    outliers = pca_setup.identify_structure_outliers(result)
    structure_ids = list(pca_setup.structure_data.keys())
    visualizer = PCAVisualizer()

    try:
        import seaborn  # noqa: F401
    except ImportError:
        # seaborn is an optional extra; the guard must fail honestly and
        # name it (both branches asserted — no silent skips).
        with pytest.raises(ImportError, match="seaborn"):
            visualizer.create_pca_summary_plots(
                result, structure_ids, outliers, tmp_path, "structure_pca"
            )
    else:
        plots = visualizer.create_pca_summary_plots(
            result, structure_ids, outliers, tmp_path, "structure_pca"
        )
        assert plots
        assert all(Path(p).is_file() for p in plots.values())


if __name__ == "__main__":
    raise SystemExit(pytest.main([__file__, "-v"]))