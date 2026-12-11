#!/usr/bin/env python3
"""CURVES+ integration contracts (F11 rewrite of the old
return-True/return-False script).

CURVES+ is an external tool; when its executable is absent the whole
module is skipped once, at collection, with that name. Once skipped in,
every tested behavior is a real assert: an extraction or H-bond failure
fails the test instead of returning False.
"""

import shutil
from pathlib import Path

import pytest


def _curves_executable():
    for path in ('Cur+', 'curves+', '/usr/local/bin/Cur+', '/opt/curves/Cur+',
                 Path.home() / 'curves_plus' / 'Cur+'):
        if shutil.which(str(path)) or (isinstance(path, Path) and path.is_file()):
            return str(path)
    return None


CURVES_AVAILABLE = _curves_executable() is not None

pytestmark = pytest.mark.skipif(
    not CURVES_AVAILABLE, reason="CURVES+ executable not found "
    "(install via ./install_curves_plus.sh or from bisi.ibcp.fr/tools/curves_plus)")

DATA = Path(__file__).parent / "data"
DNA_STRUCTURE = DATA / "proteins_pdb" / "p456_02_experimental.pdb"


@pytest.fixture(scope="module")
def analyzer():
    from biostructbenchmark.analysis.curves import CurvesAnalyzer
    return CurvesAnalyzer()


@pytest.fixture(scope="module")
def dna_structure():
    if not DNA_STRUCTURE.exists():
        pytest.skip("DNA-containing test structure not found")
    return DNA_STRUCTURE


def test_curves_executable_responds(analyzer):
    import subprocess
    result = subprocess.run([analyzer.curves_exe, '-h'],
                            capture_output=True, text=True, timeout=10)
    assert result.returncode in (0, 1), (
        f"CURVES+ help probe failed: {result.stderr[:200]}")


def test_extract_dna_chains_produces_file(analyzer, dna_structure, tmp_path):
    from biostructbenchmark.core.io import get_structure
    structure = get_structure(dna_structure)
    assert structure is not None, "DNA test structure failed to load"

    dna_file = analyzer._extract_dna_chains(dna_structure, tmp_path)
    assert dna_file.exists(), "DNA extraction produced no file"
    assert dna_file.stat().st_size > 0, "DNA extraction produced an empty file"


def test_detect_hydrogen_bonds(analyzer, dna_structure):
    hbonds = analyzer.detect_hydrogen_bonds(dna_structure)
    assert isinstance(hbonds, list)
    for bond in hbonds[:3]:
        assert bond.donor_residue and bond.acceptor_residue
        assert 0.0 < bond.distance <= 3.5, (
            f"bond {bond.donor_residue}->{bond.acceptor_residue} outside "
            f"the 3.5 A cutoff: {bond.distance}")


if __name__ == "__main__":
    pytest.main([__file__, "-v"])
