#!/usr/bin/env python3
"""Advanced integration contracts (F11 rewrite of the old
print-and-return-bool script).

The old module scored itself at >= 4/6 imports and returned True; an
import error read as a pass. Every imported module here is a real
requirement now: a broken import, a missing CLI flag, or a wrong
version resolution fails the test.

Optional-dependency imports (visualization/seaborn/networkx/sklearn)
are not asserted here: their absence is reported honestly at use
sites, and the modules themselves guard them.
"""

import pytest

from biostructbenchmark import cli as cli_mod


def test_all_modules_import():
    """Every package module imports — an ImportError is a failure, not a
    scored warning."""
    import biostructbenchmark
    import biostructbenchmark.__main__
    import biostructbenchmark.core.alignment
    import biostructbenchmark.core.io
    import biostructbenchmark.analysis.curves
    import biostructbenchmark.analysis.hbond
    import biostructbenchmark.visualization.curves_plots

    assert biostructbenchmark.__name__ == "biostructbenchmark"


def test_cli_pipeline_chain():
    """CLI -> IO -> Alignment import chain and its smallest contracts."""
    from biostructbenchmark.core.alignment import compare_structures
    from biostructbenchmark.core.io import get_structure, validate_file
    from biostructbenchmark.analysis.curves import CurvesAnalyzer

    assert callable(compare_structures)
    assert callable(get_structure)
    assert callable(validate_file)

    parser = cli_mod.create_argument_parser()
    assert parser is not None

    # The executable search that backs CurvesAnalyzer is allowed to find
    # nothing here; a missing executable is a refused construction, not
    # a None path the caller discovers later.
    with pytest.raises(RuntimeError):
        CurvesAnalyzer(curves_executable="/nonexistent/Cur+")


def test_version_resolution_is_honest():
    """get_version resolves from package metadata and never fabricates a
    higher one (F18)."""
    version = cli_mod.get_version()
    assert version is not None and version.strip() != ""
    # The shipped version triple is 0.0.1: anything presenting as
    # 1.x.y is the old hardcoded fallback talking.
    major = int(str(version).split('.')[0])
    assert major < 1, f"version {version!r} claims a 1.x release that was never made"


def test_cli_documented_flags_exist():
    """Every analysis flag the README names exists in the parser.
    (--parallel is exempted: it is documented as an accepted no-op with
    an honest warning.) The phantom --save-residue-data must stay gone."""
    parser = cli_mod.create_argument_parser()
    flags = set()
    for action in parser._actions:
        flags.update(getattr(action, 'option_strings', []))
    assert '--save-residue-data' not in flags, \
        "phantom --save-residue-data flag returned (README/CLI desync)"
    for flag in ('--visualize', '--hbond', '--bfactor', '--curves', '--dssr'):
        assert flag in flags, f"CLI flag {flag} missing from parser"


def test_curves_dataclasses():
    """CURVES+ result dataclasses hold the documented fields."""
    from biostructbenchmark.analysis.curves import CurvesParameters, HydrogenBond

    params = CurvesParameters(
        shear=0.1, stretch=0.2, stagger=0.3,
        buckle=1.0, propeller=2.0, opening=3.0,
        shift=0.4, slide=0.5, rise=3.2,
        tilt=1.5, roll=2.5, twist=36.0)
    assert params.twist == pytest.approx(36.0)

    hbond = HydrogenBond(
        donor_residue="ARG_10", donor_atom="NH1",
        acceptor_residue="DG_5", acceptor_atom="N7",
        distance=2.8, angle=165.0, strength="strong")
    assert hbond.distance == pytest.approx(2.8)
    assert hbond.strength == "strong"


if __name__ == "__main__":
    pytest.main([__file__, "-v"])
