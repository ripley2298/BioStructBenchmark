#!/usr/bin/env python3
"""
DSSR integration tests for BioStructBenchmark.

Rewritten per doctrine review 2026-12-10 (finding F11):
- The old version imported everything inside the function under a
  try/except that returned False — pytest ignores return values, so import
  failures "passed". Imports are top-level now.
- It also targeted an API that no longer exists (BasePairParameters,
  _parse_dssr_output, dssr_exe, dict-based compare_structures). This tests
  the current DSSRAnalyzer/DSSRParameters surface.
- No x3dna-dssr binary is required: the analyzer's executable check is
  stubbed where analysis is exercised, and the clean-failure path without
  the binary is asserted directly.
"""

import warnings
from pathlib import Path

import pytest

from biostructbenchmark.analysis.dssr import DSSRAnalyzer, DSSRParameters

DATA_DIR = Path(__file__).resolve().parent / 'data'


@pytest.fixture
def analyzer_no_binary_check(monkeypatch):
    """DSSRAnalyzer with the x3dna-dssr executable check stubbed out, so
    the Python-side logic can be tested without the binary installed."""
    monkeypatch.setattr(DSSRAnalyzer, '_verify_dssr_installation',
                        lambda self: None)
    return DSSRAnalyzer()


class TestDSSRWithoutBinary:
    """Behavior on a machine without x3dna-dssr installed."""

    def test_analyzer_fails_cleanly_without_binary(self):
        """Constructor raises RuntimeError with an install hint — not a
        traceback-free hang or a fabricated empty result."""
        with pytest.raises(RuntimeError) as exc_info:
            DSSRAnalyzer(dssr_command='definitely-not-a-real-command-xyz')
        assert 'X3DNA-DSSR' in str(exc_info.value)

    def test_analyze_structure_missing_file_returns_none(self, analyzer_no_binary_check):
        """A missing PDB warns and returns None (no exception, no fake data)."""
        missing = DATA_DIR / 'no_such_structure.pdb'
        assert not missing.exists()
        with warnings.catch_warnings(record=True) as caught:
            warnings.simplefilter('always')
            result = analyzer_no_binary_check.analyze_structure(missing)
        assert result is None
        assert any('not found' in str(w.message) for w in caught)


class TestDSSRParameters:
    """The measured-only parameter container (review finding F5)."""

    def test_defaults_are_none_not_fabricated(self):
        params = DSSRParameters('test', 'Experimental')
        assert params.base_pairs is None
        assert params.helical_twist is None
        assert params.major_groove_width is None
        assert params.minor_groove_width is None
        assert params.stacking_energy is None

    def test_to_dict_columns(self):
        d = DSSRParameters('1bom', 'Experimental',
                           base_pairs=12, helical_twist=36.0).to_dict()
        assert d['Structure'] == '1bom'
        assert d['Type'] == 'Experimental'
        assert d['BasePairs'] == 12
        assert d['Twist(°)'] == 36.0
        assert d['MajorGroove(Å)'] is None  # unspecified = None, never 12.0


class TestDSSRComparison:
    """compare_structures / export_results with stubbed per-structure analysis."""

    @pytest.fixture
    def stubbed_analyzer(self, analyzer_no_binary_check, monkeypatch):
        """Analyzer whose analyze_structure returns fixed measured params."""
        def fake_analyze(pdb_path, structure_type="Unknown"):
            path = Path(pdb_path)
            if structure_type == "Experimental":
                return DSSRParameters(path.stem, "Experimental",
                                      base_pairs=12, helical_twist=36.0,
                                      major_groove_width=13.5,
                                      minor_groove_width=6.8,
                                      stacking_energy=-30.0)
            return DSSRParameters(path.stem, "Predicted",
                                  base_pairs=12, helical_twist=38.5,
                                  major_groove_width=13.9,
                                  minor_groove_width=7.1,
                                  stacking_energy=-29.0)
        monkeypatch.setattr(analyzer_no_binary_check, 'analyze_structure',
                            fake_analyze)
        return analyzer_no_binary_check

    def test_compare_structures_returns_df_and_stats(self, stubbed_analyzer, tmp_path):
        exp_file = DATA_DIR / 'proteins_pdb' / 'p456_02_experimental.pdb'
        pred_file = DATA_DIR / 'proteins_cif' / 'p456_02_predicted.cif'
        assert exp_file.exists() and pred_file.exists()

        df, stats = stubbed_analyzer.compare_structures([exp_file], [pred_file])

        assert len(df) == 2
        assert set(df['Type']) == {'Experimental', 'Predicted'}
        # Twist difference is 2.5° — below the 5° warning threshold
        # (warning comes from a numpy comparison, so test truthiness, not identity)
        assert stats['Twist(°)']['difference'] == pytest.approx(2.5)
        assert not stats['Twist(°)']['warning']
        # Groove difference 0.4 Å is below the 0.5 Å threshold
        assert not stats['MajorGroove(Å)']['warning']

    def test_compare_structures_warns_above_threshold(self, stubbed_analyzer,
                                                      monkeypatch, tmp_path):
        """A large twist deviation must raise the warning flag."""
        def fake_analyze(pdb_path, structure_type="Unknown"):
            twist = 36.0 if structure_type == "Experimental" else 45.0
            return DSSRParameters(Path(pdb_path).stem, structure_type,
                                  helical_twist=twist)
        monkeypatch.setattr(stubbed_analyzer, 'analyze_structure', fake_analyze)

        exp_file = DATA_DIR / 'proteins_pdb' / 'p456_02_experimental.pdb'
        pred_file = DATA_DIR / 'proteins_cif' / 'p456_02_predicted.cif'
        _, stats = stubbed_analyzer.compare_structures([exp_file], [pred_file])
        # 9° deviation exceeds the 5° threshold (np.bool_ from the numpy
        # comparison — truthiness, not identity)
        assert stats['Twist(°)']['warning']

    def test_compare_structures_raises_when_nothing_analyzable(self, analyzer_no_binary_check,
                                                               monkeypatch):
        """If every structure fails to analyze, that is an error — not an
        empty report."""
        monkeypatch.setattr(analyzer_no_binary_check, 'analyze_structure',
                            lambda p, structure_type="Unknown": None)
        with pytest.raises(RuntimeError, match='No structures'):
            analyzer_no_binary_check.compare_structures(['x.pdb'], ['y.pdb'])

    def test_export_results_writes_csv(self, analyzer_no_binary_check, tmp_path):
        import pandas as pd
        df = pd.DataFrame([
            DSSRParameters('a', 'Experimental', base_pairs=10).to_dict(),
            DSSRParameters('b', 'Predicted', base_pairs=11).to_dict(),
        ])
        out = tmp_path / 'dssr_results.csv'
        analyzer_no_binary_check.export_results(df, out)
        assert out.exists()
        content = out.read_text()
        assert 'Structure' in content and 'BasePairs' in content
        assert len(content.strip().splitlines()) == 3  # header + 2 rows