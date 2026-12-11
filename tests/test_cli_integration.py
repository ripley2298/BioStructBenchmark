"""
Tests for CLI integration with multi-frame alignment.

Rewritten against the real API (doctrine review 2026-12-10, finding F11):
- The -e/-p argparse types validate path existence (validate_path with
  must_exist=True), so tests use real temporary PDB files instead of
  nonexistent 'exp.pdb' strings, and the Path-mocking theater is gone.
- The multi-frame container is ``MultiFrameResult`` in
  ``biostructbenchmark.__main__``; there is no ``MultiFrameAlignmentResult``
  and no ``perform_multi_frame_alignment`` in core.alignment (both were
  phantoms the old tests patched/imported). The runner is
  ``run_multi_frame_alignment``.
- The exported JSON uses ``detailed_analysis`` (not ``detailed``) and
  ``get_summary()`` reports ``global_rmsd`` / ``dna_positioning_rmsd`` /
  ``dna_structure_rmsd`` (not ``full_structure_rmsd``).
"""

import json
import numpy as np
import pytest
from pathlib import Path
from types import SimpleNamespace
from unittest.mock import Mock, patch

from biostructbenchmark.core.alignment import AlignmentResult, ResidueRMSD

MINIMAL_PDB = (
    "ATOM      1  CA  ALA A  10       0.000   0.000   0.000  1.00 20.00           C\n"
    "END\n"
)


def _write_structure(path: Path) -> Path:
    path.write_text(MINIMAL_PDB)
    return path


def _make_alignment(rmsd: float, frame: str = 'multi') -> AlignmentResult:
    """A real AlignmentResult with the full current constructor."""
    residues = [
        ResidueRMSD("ALA_1", "ALA", "A", 1, rmsd, 5, "protein"),
        ResidueRMSD("DG_2", "DG", "B", 2, rmsd + 0.5, 10, "dna"),
    ]
    return AlignmentResult(
        overall_rmsd=rmsd,
        residue_rmsds=residues,
        chain_rmsds=[],
        transformation_matrix=np.eye(4),
        rotation_matrix=np.eye(3),
        translation_vector=np.zeros(3),
        aligned_atom_count=15,
        reference_frame=frame,
        aligned_predicted_structure=None,
        reference_structure=None,
    )


def _make_multiframe_result():
    from biostructbenchmark.__main__ import MultiFrameResult
    return MultiFrameResult({
        'global': _make_alignment(3.0),
        'protein_centric': _make_alignment(2.5),
        'dna_centric': _make_alignment(2.0),
    })


class TestCLIMultiFrameIntegration:
    """Test suite for CLI multi-frame alignment integration"""

    def test_cli_multi_frame_flag(self, tmp_path):
        """Test that --multi-frame flag is recognized (real input files)"""
        from biostructbenchmark.cli import create_argument_parser

        exp = _write_structure(tmp_path / 'exp.pdb')
        pred = _write_structure(tmp_path / 'pred.pdb')

        parser = create_argument_parser()
        args = parser.parse_args([
            '-e', str(exp),
            '-p', str(pred),
            '--multi-frame'
        ])

        assert args.multi_frame is True

    def test_cli_reference_frame_multi(self, tmp_path):
        """Test that reference-frame=multi triggers multi-frame"""
        from biostructbenchmark.cli import create_argument_parser, validate_arguments

        exp = _write_structure(tmp_path / 'exp.pdb')
        pred = _write_structure(tmp_path / 'pred.pdb')
        out = tmp_path / 'output'

        parser = create_argument_parser()
        args = parser.parse_args([
            '-e', str(exp),
            '-p', str(pred),
            '-o', str(out),
            '--reference-frame', 'multi'
        ])

        validated = validate_arguments(args)
        assert validated.multi_frame is True
        assert validated.reference_frame == 'multi'
        assert out.is_dir()

    def test_all_benchmarks_includes_multi_frame(self):
        """Test that --all-benchmarks includes multi-frame analysis"""
        from biostructbenchmark.cli import get_analysis_flags

        args = Mock()
        args.all_benchmarks = True
        for name in ('multi_frame', 'rmsd_only', 'curves', 'bfactor',
                     'consensus', 'mutations', 'hbond', 'dssr', 'visualize'):
            setattr(args, name, False)

        flags = get_analysis_flags(args)

        assert flags['multi_frame'] is True
        assert flags['curves'] is True
        assert flags['bfactor'] is True

    def test_export_multi_frame_results(self, tmp_path):
        """Test export of multi-frame results with the real container"""
        from biostructbenchmark.cli import export_multi_frame_results

        result = _make_multiframe_result()
        output_dir = tmp_path / 'export'
        output_dir.mkdir()

        export_multi_frame_results(result, output_dir, 'both')

        # CSV files exist for each frame
        assert (output_dir / "rmsd_full_structure.csv").exists()
        assert (output_dir / "rmsd_dna_to_protein.csv").exists()
        assert (output_dir / "rmsd_dna_standalone.csv").exists()

        # JSON file exists and parses (content, not just existence)
        json_path = output_dir / "multi_frame_analysis.json"
        assert json_path.exists()
        with open(json_path) as f:
            data = json.load(f)

        assert 'summary' in data
        assert 'detailed_analysis' in data
        # get_summary() keys (renamed from the old full_structure_rmsd)
        assert data['summary']['global_rmsd'] == 3.0
        assert data['summary']['dna_positioning_rmsd'] == 2.5
        assert data['summary']['dna_structure_rmsd'] == 2.0
        # detailed_analysis carries the per-frame numbers
        assert data['detailed_analysis']['global_alignment']['overall_rmsd_angstrom'] == 3.0
        assert data['detailed_analysis']['dna_positioning']['overall_rmsd_angstrom'] == 2.5
        assert data['detailed_analysis']['dna_structure']['overall_rmsd_angstrom'] == 2.0

    @patch('biostructbenchmark.cli.export_multi_frame_results')
    @patch('biostructbenchmark.cli.print_multi_frame_summary')
    @patch('biostructbenchmark.core.alignment.align_structures_three_frames')
    @patch('biostructbenchmark.core.io.get_structure')
    def test_main_calls_multi_frame(self, mock_get_structure, mock_three_frames,
                                    mock_print, mock_export, tmp_path):
        """Test that run_multi_frame_alignment wires the three-frame API,
        wraps it in MultiFrameResult, and returns the summary (real API,
        not the phantom perform_multi_frame_alignment)."""
        from biostructbenchmark.__main__ import run_multi_frame_alignment

        global_frame = _make_alignment(3.0)
        protein_frame = _make_alignment(2.5)
        dna_frame = _make_alignment(2.0)
        mock_three_frames.return_value = {
            'global': global_frame,
            'protein_centric': protein_frame,
            'dna_centric': dna_frame,
        }

        exp = _write_structure(tmp_path / 'exp.pdb')
        pred = _write_structure(tmp_path / 'pred.pdb')
        output_dir = tmp_path / 'out'
        output_dir.mkdir()

        args = SimpleNamespace(quiet=True, verbose=False,
                               save_aligned=False, output_format='both')

        result = run_multi_frame_alignment(exp, pred, output_dir, args)

        mock_three_frames.assert_called_once()
        mock_export.assert_called_once()
        # Summary carries the frame values under the real key names...
        assert result['global_rmsd'] == 3.0
        assert result['dna_positioning_rmsd'] == 2.5
        assert result['dna_structure_rmsd'] == 2.0
        # ...plus the raw container for visualization
        raw = result['_raw_result']
        assert raw.full_structure is global_frame
        assert raw.dna_to_protein is protein_frame
        assert raw.dna_to_dna is dna_frame

    def test_cli_help_shows_multi_frame(self):
        """Test that help text includes multi-frame options.

        argparse wraps option help across lines, so phrases are matched
        against whitespace-normalized text.
        """
        from biostructbenchmark.cli import create_argument_parser

        parser = create_argument_parser()
        help_text = ' '.join(parser.format_help().split())

        assert '--multi-frame' in help_text
        assert 'multi-frame alignment' in help_text.lower()
        assert 'reference frames' in help_text.lower()

    def test_legacy_compatibility(self):
        """Test that legacy CLI format still works"""
        from biostructbenchmark.cli import create_argument_parser, validate_arguments

        parser = create_argument_parser()

        # Test legacy positional arguments
        args = parser.parse_args(['obs.pdb', 'pred.pdb'])

        assert args.legacy_files == ['obs.pdb', 'pred.pdb']

        # Mock file existence
        with patch('biostructbenchmark.cli.validate_path') as mock_validate:
            mock_validate.return_value = Path('test.pdb')

            with patch.object(Path, 'mkdir'):
                args.output = Path('output')
                validated = validate_arguments(args)

                # Should set experimental and predicted from legacy
                assert validated.experimental is not None
                assert validated.predicted is not None
                assert validated.rmsd_only is True  # Default for legacy


class TestCLIErrorHandling:
    """Test error handling in CLI"""

    def test_missing_predicted_error(self, tmp_path):
        """Test error when predicted is missing with experimental"""
        from biostructbenchmark.cli import create_argument_parser, validate_arguments

        exp = _write_structure(tmp_path / 'exp.pdb')

        parser = create_argument_parser()
        args = parser.parse_args(['-e', str(exp)])
        assert args.predicted is None

        with pytest.raises(SystemExit):
            validate_arguments(args)

    def test_verbose_quiet_conflict(self):
        """Test that verbose and quiet are mutually exclusive"""
        from biostructbenchmark.cli import validate_arguments

        args = Mock()
        args.verbose = True
        args.quiet = True
        args.experimental = Path('exp.pdb')
        args.predicted = Path('pred.pdb')
        args.legacy_files = []
        args.output = Path('output')
        args.all_benchmarks = False
        args.multi_frame = False
        args.rmsd_only = False
        args.curves = False
        args.bfactor = False
        args.consensus = False
        args.mutations = False
        args.visualize = False
        args.reference_frame = 'full'
        args.parallel = None
        args.export_all = False

        with pytest.raises(SystemExit):
            validate_arguments(args)


def test_integration_workflow(tmp_path):
    """Test the complete CLI workflow: parsing -> flags -> interpretation."""
    from biostructbenchmark.cli import (
        create_argument_parser,
        get_analysis_flags,
        validate_arguments,
        interpret_dna_positioning,
        interpret_dna_accuracy,
        generate_comparative_analysis,
    )

    exp = _write_structure(tmp_path / 'test_exp.pdb')
    pred = _write_structure(tmp_path / 'test_pred.pdb')
    out = tmp_path / 'test_output'

    # 1. CLI parsing with real files
    parser = create_argument_parser()
    args = parser.parse_args([
        '-e', str(exp),
        '-p', str(pred),
        '-o', str(out),
        '--multi-frame',
        '--export-all',
        '--verbose'
    ])
    assert args.multi_frame is True
    assert args.export_all is True

    # 2. Validation creates the output directory and derives export flags
    validated = validate_arguments(args)
    assert out.is_dir()
    assert validated.save_aligned is True
    assert validated.output_format == 'both'

    # 3. Analysis flag extraction
    flags = get_analysis_flags(validated)
    assert flags['multi_frame'] is True
    assert flags['rmsd'] is True

    # 4. Result interpretation uses the canonical scales
    assert interpret_dna_positioning(3.5) == "Good - Minor interface positioning errors"
    assert interpret_dna_positioning(6.0) == "Moderate - Significant interface errors"
    assert interpret_dna_accuracy(2.5) == "Good - Minor geometric distortions"

    # 5. Comparative analysis responds to the error split
    mock_result = Mock()
    mock_result.dna_to_protein.overall_rmsd = 5.0
    mock_result.dna_to_dna.overall_rmsd = 2.0
    analysis = generate_comparative_analysis(mock_result)
    assert 'positioning relative to protein is poor' in analysis


if __name__ == '__main__':
    pytest.main([__file__, '-v'])