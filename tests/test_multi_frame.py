"""
Tests for the multi-frame alignment functionality.

The old version wrapped the whole operation under test in
``try/except -> pytest.skip`` and skipped the AlignmentResult constructor
test on TypeError — both fail-green patterns (doctrine review 2026-12-10,
finding F11). Failures now surface; the tests run against the data that
ships in tests/data.
"""

import pytest
import numpy as np
from pathlib import Path
from biostructbenchmark.core.alignment import (
    align_structures_three_frames,
    ResidueRMSD,
    AlignmentResult
)
from biostructbenchmark.core.io import get_structure


class TestMultiFrameAlignment:
    """Test suite for multi-frame alignment functionality"""

    def test_residue_rmsd_dataclass(self):
        """Test ResidueRMSD dataclass functionality"""
        residue_rmsd = ResidueRMSD(
            residue_id="A:123",
            residue_type="ALA",
            chain_id="A",
            position=123,
            rmsd=1.5,
            atom_count=10,
            molecule_type="protein"
        )

        assert residue_rmsd.residue_id == "A:123"
        assert residue_rmsd.residue_type == "ALA"
        assert residue_rmsd.rmsd == 1.5
        assert residue_rmsd.molecule_type == "protein"

    @pytest.fixture
    def test_data_dir(self):
        """Get path to test data directory"""
        return Path(__file__).parent / "data"

    def test_multi_frame_alignment_with_test_data(self, test_data_dir):
        """Test multi-frame alignment on the real test structures.

        All three reference frames must come back as AlignmentResults with
        non-negative RMSDs — no exception-swallowing skip.
        """
        exp_path = test_data_dir / "proteins_pdb" / "p456_02_experimental.pdb"
        pred_path = test_data_dir / "proteins_cif" / "p456_02_predicted.cif"
        assert exp_path.exists(), f"test data missing: {exp_path}"
        assert pred_path.exists(), f"test data missing: {pred_path}"

        # Load structures
        exp_structure = get_structure(exp_path)
        pred_structure = get_structure(pred_path)
        assert exp_structure is not None and pred_structure is not None

        # Run multi-frame alignment
        results = align_structures_three_frames(exp_structure, pred_structure)

        assert isinstance(results, dict), "Should return dictionary of results"

        # All three reference frames must be present
        expected_keys = ['global', 'dna_centric', 'protein_centric']
        for key in expected_keys:
            assert key in results, f"Missing reference frame: {key}"
            result = results[key]
            assert isinstance(result, AlignmentResult)
            assert hasattr(result, 'overall_rmsd'), f"Result {key} should have overall_rmsd"
            assert result.overall_rmsd >= 0, f"RMSD should be non-negative for {key}"


    def test_alignment_result_attributes(self):
        """Test that AlignmentResult carries the full current constructor."""
        result = AlignmentResult(
            overall_rmsd=2.5,
            residue_rmsds=[],
            chain_rmsds=[],
            transformation_matrix=np.eye(4),
            rotation_matrix=np.eye(3),
            translation_vector=np.zeros(3),
            aligned_atom_count=100,
            reference_frame="test",
            aligned_predicted_structure=None,
            reference_structure=None
        )

        assert result.overall_rmsd == 2.5
        assert result.aligned_atom_count == 100
        assert result.reference_frame == "test"
        assert result.chain_rmsds == []


if __name__ == "__main__":
    pytest.main([__file__, "-v"])