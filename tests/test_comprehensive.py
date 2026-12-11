"""
Comprehensive test suite for BioStructBenchmark
Tests all existing components for functionality and integration.

Doctrine review 2026-12-10 (finding F11 family): this file was named
comprehensive_tests.py, which matches NEITHER pytest collection pattern
(test_*.py, *_test.py) — its 23 tests had never run in any suite execution.
Renamed to test_comprehensive.py and its stale tests fixed against the
current API (removed orientation_error, atom-weighted molecule RMSDs,
full AlignmentResult constructor, phantom is_protein_residue /
is_dna_residue / calculate_atom_rmsd functions, current CSV column names,
compare_structures' TypeError guard for paths).
"""
import argparse
import pytest
import numpy as np
from pathlib import Path
from unittest.mock import patch, mock_open
import json
import csv

DATA_DIR = Path(__file__).resolve().parent / 'data'

# ============================================================================
# TEST: biostructbenchmark/core/io.py
# ============================================================================

class TestCoreIO:
    """Test suite for core I/O functionality"""
    
    def test_file_type_detection(self):
        """Test file type detection"""
        from biostructbenchmark.core.io import file_type
        
        assert file_type(Path("test.pdb")) == ".pdb"
        assert file_type(Path("test.cif")) == ".cif"
        assert file_type(Path("test.PDB")) == ".pdb"
        assert file_type(Path("test.mmcif")) == ".mmcif"
    
    def test_parser_creation(self):
        """Test parser instance creation and caching"""
        from biostructbenchmark.core.io import file_parser, _parsers
        
        # Clear cache
        _parsers.clear()
        
        # Test PDB parser
        pdb_path = Path("test.pdb")
        parser1 = file_parser(pdb_path)
        parser2 = file_parser(Path("another.pdb"))

        assert parser1 is parser2  # Should be same cached instance
        # Cache is keyed by extension kind without the dot (io.py rewrite)
        assert "pdb" in _parsers
    
    def test_validate_file_missing(self):
        """Test validation of missing file"""
        from biostructbenchmark.core.io import validate_file
        
        missing_file = Path("nonexistent.pdb")
        assert validate_file(missing_file) == False
    
    def test_get_structure_valid(self):
        """Test loading valid structure (data ships with the repo; a
        missing file is a hard error, not a skip)"""
        from biostructbenchmark.core.io import get_structure

        pdb_path = DATA_DIR / 'proteins_pdb' / '1bom.pdb'
        assert pdb_path.exists(), f"test data missing: {pdb_path}"

        structure = get_structure(pdb_path)
        assert structure is not None
        assert len(list(structure.get_models())) > 0


# ============================================================================
# TEST: biostructbenchmark/core/alignment.py
# ============================================================================

class TestCoreAlignment:
    """Test suite for structure alignment"""
    
    def test_residue_rmsd_dataclass(self):
        """Test ResidueRMSD dataclass"""
        from biostructbenchmark.core.alignment import ResidueRMSD
        
        rmsd = ResidueRMSD(
            residue_id="ALA_10",
            residue_type="ALA",
            chain_id="A",
            position=10,
            rmsd=2.5,
            atom_count=5,
            molecule_type="protein"
        )
        
        assert rmsd.residue_id == "ALA_10"
        assert rmsd.rmsd == 2.5
        assert rmsd.molecule_type == "protein"
    
    def test_alignment_result_dataclass(self):
        """Test AlignmentResult dataclass (full current constructor)"""
        from biostructbenchmark.core.alignment import AlignmentResult

        result = AlignmentResult(
            overall_rmsd=3.2,
            residue_rmsds=[],
            chain_rmsds=[],
            transformation_matrix=np.eye(4),
            rotation_matrix=np.eye(3),
            translation_vector=np.zeros(3),
            aligned_atom_count=100,
            reference_frame="full",
            aligned_predicted_structure=None,
            reference_structure=None
        )

        assert result.overall_rmsd == 3.2
        assert result.aligned_atom_count == 100
        assert result.rotation_matrix.shape == (3, 3)

    def test_unit_classification_properties(self):
        """Test protein/DNA unit classification.

        Replaces tests for ``is_protein_residue``/``is_dna_residue``,
        functions that do not exist in the package (phantoms — the old
        suite was never collected, so the phantom imports were never
        exercised). The real API is the molecule_type-driven property
        pair on ResidueRMSD plus the unit_id/unit_type nomenclature.
        """
        from biostructbenchmark.core.alignment import ResidueRMSD

        protein = ResidueRMSD("ALA_10", "ALA", "A", 10, 2.5, 5, "protein")
        dna = ResidueRMSD("DG_5", "DG", "B", 5, 3.2, 10, "dna")

        assert protein.is_protein and not protein.is_dna
        assert dna.is_dna and not dna.is_protein
        # Nomenclature: unit_id/unit_type mirror the structural-unit fields
        assert protein.unit_id == "ALA_10" and protein.unit_type == "ALA"
        assert dna.unit_id == "DG_5" and dna.unit_type == "DG"

    def test_export_residue_rmsd_csv(self, tmp_path):
        """Test CSV export functionality (current column names)"""
        from biostructbenchmark.core.alignment import export_residue_rmsd_csv, ResidueRMSD

        residue_rmsds = [
            ResidueRMSD("ALA_10", "ALA", "A", 10, 2.5, 5, "protein"),
            ResidueRMSD("DG_5", "DG", "B", 5, 3.2, 10, "dna")
        ]

        output_file = tmp_path / "test_rmsd.csv"
        export_residue_rmsd_csv(residue_rmsds, output_file)

        assert output_file.exists()

        # Verify content (unit_id / all_atom_rmsd / unit_class nomenclature)
        with open(output_file) as f:
            reader = csv.DictReader(f)
            rows = list(reader)
            assert len(rows) == 2
            assert rows[0]['unit_id'] == "ALA_10"
            assert rows[1]['molecule_type'] == "dna"
            assert rows[1]['unit_class'] == "nucleotide"
            assert float(rows[0]['all_atom_rmsd']) == pytest.approx(2.5)


# ============================================================================
# TEST: biostructbenchmark/core/metrics.py
# ============================================================================

class TestCoreMetrics:
    """Test suite for metrics calculations"""
    
    def test_error_components_dataclass(self):
        """Test ErrorComponents dataclass (no fabricated orientation_error)"""
        from biostructbenchmark.core.metrics import ErrorComponents

        error = ErrorComponents(
            translation_error=2.0,
            total_error=3.5,
            translation_vector=np.array([1, 2, 3]),
            rotation_angle=30.0
        )

        assert error.translation_error == 2.0
        assert error.rotation_angle == 30.0
        assert not hasattr(error, 'orientation_error')
    
    def test_calculate_residue_statistics(self):
        """Test statistical calculations"""
        from biostructbenchmark.core.metrics import calculate_residue_statistics
        from biostructbenchmark.core.alignment import ResidueRMSD
        
        residue_rmsds = [
            ResidueRMSD("ALA_10", "ALA", "A", 10, 2.0, 5, "protein"),
            ResidueRMSD("GLY_11", "GLY", "A", 11, 3.0, 5, "protein"),
            ResidueRMSD("VAL_12", "VAL", "A", 12, 4.0, 5, "protein")
        ]
        
        stats = calculate_residue_statistics(residue_rmsds)
        
        assert stats['mean_rmsd'] == 3.0
        assert stats['min_rmsd'] == 2.0
        assert stats['max_rmsd'] == 4.0
        assert 'std_rmsd' in stats
    
    def test_identify_outlier_residues(self):
        """Test outlier identification"""
        from biostructbenchmark.core.metrics import identify_outlier_residues
        from biostructbenchmark.core.alignment import ResidueRMSD
        
        residue_rmsds = [
            ResidueRMSD(f"RES_{i}", "ALA", "A", i, float(i), 5, "protein")
            for i in range(1, 11)
        ]
        
        worst, best = identify_outlier_residues(residue_rmsds, n_worst=3, n_best=3)
        
        assert len(worst) == 3
        assert len(best) == 3
        assert worst[0][1] == 10.0  # Highest RMSD
        assert best[0][1] == 1.0    # Lowest RMSD
    
    def test_calculate_molecule_specific_rmsd(self):
        """Test molecule-specific RMSD calculation"""
        from biostructbenchmark.core.metrics import calculate_molecule_specific_rmsd
        from biostructbenchmark.core.alignment import ResidueRMSD
        
        residue_rmsds = [
            ResidueRMSD("ALA_10", "ALA", "A", 10, 2.0, 5, "protein"),
            ResidueRMSD("GLY_11", "GLY", "A", 11, 3.0, 5, "protein"),
            ResidueRMSD("DG_5", "DG", "B", 5, 4.0, 10, "dna"),
            ResidueRMSD("DA_6", "DA", "B", 6, 5.0, 10, "dna")
        ]
        
        protein_rmsd, dna_rmsd = calculate_molecule_specific_rmsd(residue_rmsds)

        # Atom-weighted RMSD (the fixed estimator), not the plain mean:
        # protein: sqrt((5*2.0^2 + 5*3.0^2) / 10) = sqrt(6.5)
        # dna:     sqrt((10*4.0^2 + 10*5.0^2) / 20) = sqrt(20.5)
        assert protein_rmsd == pytest.approx(6.5 ** 0.5)
        assert dna_rmsd == pytest.approx(20.5 ** 0.5)


# ============================================================================
# TEST: biostructbenchmark/cli.py
# ============================================================================

class TestCLI:
    """Test suite for CLI functionality"""
    
    def test_validate_file_path_invalid(self):
        """Test invalid file path validation"""
        from biostructbenchmark.cli import validate_file_path
        
        with pytest.raises(argparse.ArgumentTypeError):
            validate_file_path("nonexistent_file.pdb")
    
    def test_validate_file_path_valid(self, tmp_path):
        """Test valid file path validation"""
        from biostructbenchmark.cli import validate_file_path
        
        # Create a temporary file
        test_file = tmp_path / "test.pdb"
        test_file.write_text("HEADER TEST")
        
        result = validate_file_path(str(test_file))
        assert result == test_file
    
    def test_get_version(self):
        """Test version retrieval"""
        from biostructbenchmark.cli import get_version
        
        with patch('builtins.open', mock_open(read_data='__version__ = "0.0.1"\n')):
            version = get_version()
            assert version == "0.0.1"
    
    @patch('sys.argv', ['biostructbenchmark', '--version'])
    def test_arg_parser_version(self):
        """Test version argument"""
        from biostructbenchmark.cli import arg_parser
        
        with pytest.raises(SystemExit) as exc_info:
            arg_parser()
        assert exc_info.value.code == 0


# ============================================================================
# TEST: biostructbenchmark/visualization/structure.py
# ============================================================================

class TestStructureVisualization:
    """Test suite for structure visualization"""
    
    def test_structure_visualizer_init(self):
        """Test StructureVisualizer initialization"""
        from biostructbenchmark.visualization.structure import StructureVisualizer
        
        viz = StructureVisualizer()
        assert viz.width == 800
        assert viz.height == 600
        assert viz.backend in ['py3dmol', 'matplotlib']
    
    def test_backend_selection(self):
        """Test backend selection logic"""
        from biostructbenchmark.visualization.structure import StructureVisualizer
        
        with patch('biostructbenchmark.visualization.structure.PY3DMOL_AVAILABLE', False):
            viz = StructureVisualizer()
            assert viz.backend == 'matplotlib'
    
    def test_save_summary(self, tmp_path):
        """Test summary JSON generation"""
        from biostructbenchmark.visualization.structure import StructureVisualizer
        from biostructbenchmark.core.alignment import ResidueRMSD
        
        viz = StructureVisualizer()
        
        rmsd_data = [
            ResidueRMSD("ALA_10", "ALA", "A", 10, 2.0, 5, "protein"),
            ResidueRMSD("DG_5", "DG", "B", 5, 3.0, 10, "dna")
        ]
        
        output_file = tmp_path / "summary.json"
        viz._save_summary(rmsd_data, output_file)
        
        assert output_file.exists()
        
        with open(output_file) as f:
            summary = json.load(f)
            assert summary['overall']['count'] == 2
            assert summary['overall']['mean'] == 2.5


# ============================================================================
# TEST: Integration Tests
# ============================================================================

class TestIntegration:
    """Integration tests for component interactions"""
    
    @pytest.mark.integration
    def test_full_pipeline_contracts(self, tmp_path):
        """Full-pipeline contracts, asserted instead of mocked away.

        The old version patched get_structure and passed file *paths* to
        compare_structures behind an ``if result:`` guard — vacuous (the
        fixed compare_structures raises TypeError on paths) and it could
        never fail. Now: the real guards are pinned, and report generation
        runs for real on the minimal pair.
        """
        from biostructbenchmark.core.alignment import compare_structures, ResidueRMSD
        from biostructbenchmark.core.io import get_structure
        from biostructbenchmark.visualization.structure import StructureVisualizer

        pdb_content = ("ATOM      1  CA  ALA A  10       0.000   0.000   0.000  1.00 20.00           C\n"
                       "ATOM      2  CA  GLY A  11       3.800   0.000   0.000  1.00 20.00           C\n"
                       "END\n")
        obs_file = tmp_path / "observed.pdb"
        pred_file = tmp_path / "predicted.pdb"
        obs_file.write_text(pdb_content)
        pred_file.write_text(pdb_content)

        # 1. Paths are not structures — the TypeError guard fires
        with pytest.raises(TypeError):
            compare_structures(obs_file, pred_file)

        # 2. A 2-atom pair cannot build a reference frame — honest error,
        #    not fabricated zeros (F12 contract)
        observed = get_structure(obs_file)
        predicted = get_structure(pred_file)
        assert observed is not None and predicted is not None
        with pytest.raises(ValueError):
            compare_structures(observed, predicted)

        # 3. Report generation runs for real on per-unit data
        viz = StructureVisualizer()
        output_dir = tmp_path / "results"
        rmsd_data = [
            ResidueRMSD("ALA_10", "ALA", "A", 10, 2.0, 5, "protein"),
            ResidueRMSD("DG_5", "DG", "B", 5, 3.0, 10, "dna"),
        ]
        viz.create_report(obs_file, pred_file, rmsd_data, output_dir)

        assert (output_dir / "alignment.png").exists()
        assert (output_dir / "summary.json").exists()
        summary = json.loads((output_dir / "summary.json").read_text())
        assert summary['overall']['count'] == 2
        assert summary['overall']['mean'] == pytest.approx(2.5)
    
    @pytest.mark.integration
    def test_cli_to_alignment(self, tmp_path):
        """Test CLI to alignment integration"""
        from biostructbenchmark.cli import validate_file_path
        from biostructbenchmark.core.io import validate_file
        
        # Create test file
        test_file = tmp_path / "test.pdb"
        test_file.write_text("HEADER TEST\nEND")
        
        # Test CLI validation
        validated_path = validate_file_path(str(test_file))
        assert validated_path == test_file
        
        # Test IO validation (will fail without valid PDB content)
        is_valid = validate_file(validated_path)
        assert is_valid == False  # Not a valid PDB structure


# ============================================================================
# Fixtures
# ============================================================================

@pytest.fixture
def sample_rmsd_data():
    """Sample RMSD data for testing"""
    from biostructbenchmark.core.alignment import ResidueRMSD
    
    return [
        ResidueRMSD("ALA_10", "ALA", "A", 10, 2.0, 5, "protein"),
        ResidueRMSD("GLY_11", "GLY", "A", 11, 3.0, 5, "protein"),
        ResidueRMSD("VAL_12", "VAL", "A", 12, 4.0, 5, "protein"),
        ResidueRMSD("DG_5", "DG", "B", 5, 3.5, 10, "dna"),
        ResidueRMSD("DA_6", "DA", "B", 6, 4.5, 10, "dna")
    ]


# ============================================================================
# Run Configuration
# ============================================================================

if __name__ == "__main__":
    pytest.main([__file__, "-v", "--tb=short"])
