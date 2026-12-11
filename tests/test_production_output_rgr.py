"""RGR verification tests for doctrine-review fix F9 (production_output_tests.py,
"verification theater").

Each test is written against the post-fix interface and must FAIL against the
pre-fix script:
  - phantom `biostructbenchmark.visualization.plots` import (real home: residue_plots)
  - 3-arg generate_comprehensive_metrics call (signature is 1-arg since F3)
  - phantom `backbone_rmsd` column (AlignmentResult never had that key)
  - hardcoded claims: "1.51 Å", "95%", "p < 0.05", "ready_for_publication: True",
    "analysis_completeness: 100%", "0.78 to 4.2", "75% of structures"
  - unlabeled synthetic/mock PCA dataset
  - "1.0.0" versions (package is 0.0.1)
  - anonymous type('BFactorComparison', (), {...}) mock divorced from the dataclass
  - quality bands inconsistent with cli.interpret_dna_accuracy (2/3/4.5)

Run: .venv/bin/python -m pytest tests/test_production_output_rgr.py -v
"""
import json
import sys
from pathlib import Path

import pytest

REPO_ROOT = Path(__file__).resolve().parents[1]
if str(REPO_ROOT) not in sys.path:
    sys.path.insert(0, str(REPO_ROOT))

import production_output_tests as pot  # noqa: E402

from biostructbenchmark import __version__  # noqa: E402

STAGES = [
    ('single_analysis', 'test_single_structure_analysis'),
    ('batch_analysis', 'test_batch_analysis'),
    ('pca_analysis', 'test_pca_analysis'),
    ('visualization', 'test_visualization_outputs'),
]


def _run_stage(fn, out_dir, *extra):
    """Run a stage and normalize its return to (ok, payload).

    Fixed stages return (bool, payload-or-None); pre-fix stages return a bare
    bool. Normalizing here keeps every test runnable against both trees so
    failures are about report content, not API shape.
    """
    result = fn(out_dir, *extra)
    if isinstance(result, tuple) and len(result) == 2:
        return bool(result[0]), result[1]
    return bool(result), None


@pytest.fixture(scope='module')
def pipeline(tmp_path_factory):
    """Run every stage once, against the real test data, in a hermetic tmp tree."""
    root = tmp_path_factory.mktemp('prod_outputs')
    dirs = {name: root / name for name, _ in STAGES}
    dirs['comprehensive_reports'] = root / 'comprehensive_reports'
    for d in dirs.values():
        d.mkdir(parents=True, exist_ok=True)

    ok = {}
    payloads = {}
    for name, fn_name in STAGES:
        # Stages take the FULL dirs mapping and write into their own subdir.
        stage_ok, payload = _run_stage(getattr(pot, fn_name), dirs)
        ok[name] = stage_ok
        payloads[name] = payload

    try:
        comp_ok, _ = _run_stage(pot.test_comprehensive_reports, dirs, payloads)
    except TypeError:
        # Pre-fix signature takes only output_dirs (call-time TypeError, not
        # the swallowed-in-body kind, so this fallback is sound).
        comp_ok, _ = _run_stage(pot.test_comprehensive_reports, dirs)
    ok['comprehensive_reports'] = comp_ok

    return {'dirs': dirs, 'ok': ok, 'payloads': payloads}


class TestSingleStructureStage:
    def test_stage_succeeds(self, pipeline):
        assert pipeline['ok']['single_analysis'] is True, (
            "single-structure stage must complete on the real p456_02 pair "
            "(pre-fix it crashed on the phantom 'backbone_rmsd' key)")

    def test_performance_metrics_are_real(self, pipeline):
        report_path = pipeline['dirs']['single_analysis'] / 'comprehensive_analysis.json'
        assert report_path.exists(), "comprehensive_analysis.json was not generated"
        report = json.loads(report_path.read_text())
        perf = report.get('performance_metrics', {})
        assert 'note' not in perf, f"metrics degraded to placeholder note: {perf!r}"
        assert isinstance(perf.get('overall_rmsd'), (int, float)), perf

    def test_metrics_serialized_recursively(self, pipeline):
        """StructureMetrics nests ErrorComponents (a dataclass whose
        translation_vector is an np.ndarray); serialization must be recursive."""
        report = json.loads(
            (pipeline['dirs']['single_analysis'] / 'comprehensive_analysis.json').read_text())
        perf = report['performance_metrics']
        ec = perf.get('error_components')
        assert isinstance(ec, dict) and 'translation_vector' in ec, perf

    def test_summary_csv_drops_phantom_backbone_column(self, pipeline):
        csv_path = pipeline['dirs']['single_analysis'] / 'alignment_summary.csv'
        assert csv_path.exists(), (
            "alignment_summary.csv missing — pre-fix the stage crashed on "
            "data['backbone_rmsd'], a key AlignmentResult never had")
        header = csv_path.read_text().splitlines()[0]
        assert 'Backbone' not in header
        assert 'RMSD_Overall' in header

    def test_quality_scale_matches_cli(self, pipeline):
        report = json.loads(
            (pipeline['dirs']['single_analysis'] / 'comprehensive_analysis.json').read_text())
        thresholds = json.dumps(
            report.get('structural_insights', {}).get('rmsd_thresholds', {}))
        assert '4.5' in thresholds, (
            "quality bands must match cli.interpret_dna_accuracy "
            "(excellent <2, good <3, moderate <4.5, poor >=4.5)")


class TestBatchStage:
    def test_stage_succeeds_with_real_stats(self, pipeline):
        assert pipeline['ok']['batch_analysis'] is True
        stats_path = pipeline['dirs']['batch_analysis'] / 'batch_statistics.json'
        assert stats_path.exists()
        stats = json.loads(stats_path.read_text())
        assert stats['total_structures'] >= 1
        payload = pipeline['payloads']['batch_analysis']
        if payload:  # post-fix: summary numbers must be recomputable from the pairs
            values = [p['global_rmsd'] for p in payload['pairs']]
            assert stats['average_global_rmsd'] == pytest.approx(sum(values) / len(values))

        # Every processed pair must have its detailed report on disk: pre-fix,
        # the numpy-float32 JSON failure silently dropped each pair's report
        # ("⚠ 1bom failed") even though the pair was counted in the summary.
        batch_dir = pipeline['dirs']['batch_analysis']
        for pair_id in ('1bom', 'p456_02'):
            pair_report = batch_dir / f"{pair_id}_analysis" / f"{pair_id}_detailed_analysis.json"
            assert pair_report.exists(), f"pair report missing for {pair_id}"
            # json.dump writes incrementally: the pre-fix numpy-scalar failure
            # left TRUNCATED files behind, so existence alone proves nothing.
            parsed = json.loads(pair_report.read_text())
            assert parsed['pair_id'] == pair_id


class TestPCAStage:
    def test_stage_succeeds(self, pipeline):
        assert pipeline['ok']['pca_analysis'] is True

    def test_report_labels_synthetic_dataset(self, pipeline):
        report_path = pipeline['dirs']['pca_analysis'] / 'pca_outlier_report.json'
        assert report_path.exists()
        blob = json.dumps(json.loads(report_path.read_text())).lower()
        assert 'synthetic' in blob or 'mock' in blob, (
            "the PCA stage runs on hardcoded mock data; the report must say so")


class TestVisualizationStage:
    def test_stage_succeeds(self, pipeline):
        assert pipeline['ok']['visualization'] is True, (
            "pre-fix this stage died importing the phantom module "
            "biostructbenchmark.visualization.plots (real home: residue_plots)")

    def test_uses_real_bfactor_comparison(self):
        src = Path(pot.__file__).read_text()
        assert "type('BFactorComparison'" not in src, (
            "the anonymous type() mock must be replaced with the real "
            "BFactorComparison dataclass so the schema stays in sync")


class TestComprehensiveReports:
    def test_no_fabricated_claims(self, pipeline):
        d = pipeline['dirs']['comprehensive_reports']
        files = [p for p in d.iterdir() if p.suffix in ('.json', '.html')]
        assert files, "no reports generated"
        combined = '\n'.join(p.read_text() for p in files)
        for banned in ('reliability_score', 'p < 0.05', 'ready_for_publication',
                       'analysis_completeness', '0.78 to 4.2', '75% of structures',
                       'mean RMSD: 1.51', 'consistent across multiple runs'):
            assert banned not in combined, f"fabricated-claim marker still present: {banned!r}"

    def test_numbers_derived_from_stage_payloads(self, pipeline):
        report = json.loads(
            (pipeline['dirs']['comprehensive_reports'] / 'executive_summary.json').read_text())
        perf = report.get('performance_summary')
        assert isinstance(perf, dict), (
            "executive summary must expose machine-readable derived numbers")
        batch = pipeline['payloads']['batch_analysis']
        single = pipeline['payloads']['single_analysis']
        if batch and batch.get('stats'):
            assert perf['batch_mean_global_rmsd'] == pytest.approx(
                batch['stats']['average_global_rmsd'])
            assert perf['n_pairs'] == batch['stats']['total_structures']
        if single and single.get('frames', {}).get('global'):
            assert perf['single_global_rmsd'] == pytest.approx(
                single['frames']['global']['overall_rmsd'])

    def test_versions_match_package(self, pipeline):
        d = pipeline['dirs']['comprehensive_reports']
        ex = json.loads((d / 'executive_summary.json').read_text())
        tech = json.loads((d / 'technical_report.json').read_text())
        assert ex.get('report_version') == __version__
        assert __version__ in tech['technical_details']['software_version']

    def test_without_payloads_makes_no_claims(self, tmp_path):
        """Run standalone: with no upstream results the reports must withhold
        claims ('not available'), never fall back to invented numbers."""
        ok, _ = _run_stage(pot.test_comprehensive_reports, {'comprehensive_reports': tmp_path})
        assert ok is True
        report = json.loads((tmp_path / 'executive_summary.json').read_text())
        text = json.dumps(report)
        assert 'not available' in text.lower() or 'unavailable' in text.lower()
        for banned in ('reliability_score', 'p < 0.05', 'ready_for_publication',
                       'analysis_completeness'):
            assert banned not in text