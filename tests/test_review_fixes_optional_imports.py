"""RGR verification tests for doctrine-review fixes (optional-dependency family).

Each test here is written to FAIL against the pre-fix code and PASS against
the fixed code. Run with:
    .venv/bin/python -m pytest tests/test_review_fixes_optional_imports.py -v
"""
import subprocess
import sys
import textwrap

import pytest

# Blocker installed in a subprocess so the test does not depend on whether
# sklearn/seaborn happen to be present in the current environment.
_BLOCK_IMPORT = textwrap.dedent("""
    import sys, importlib.abc

    class _Blocker(importlib.abc.MetaPathFinder):
        def __init__(self, names):
            self.names = set(names)
        def find_spec(self, fullname, path=None, target=None):
            root = fullname.split('.')[0]
            if root in self.names:
                raise ImportError(f"blocked for test: {{fullname}}")
            return None

    sys.meta_path.insert(0, _Blocker({blocked!r}))
""")


def _run_with_blocked_imports(blocked, code):
    """Run `code` in a subprocess with the given top-level modules blocked."""
    script = _BLOCK_IMPORT.format(blocked=blocked) + "\n" + code
    return subprocess.run(
        [sys.executable, "-c", script],
        capture_output=True, text=True, timeout=120,
    )


class TestAnalysisPackageImportableWithoutOptionalDeps:
    """F11 family: biostructbenchmark.analysis must import without the
    optional [pca] extra (sklearn). Pre-fix, analysis/__init__.py hard-imports
    .pca, so the whole analysis package is unimportable without sklearn.
    """

    def test_analysis_imports_without_sklearn(self):
        result = _run_with_blocked_imports(
            ["sklearn"],
            "import biostructbenchmark.analysis as a\n"
            "assert a.SecondaryStructureAnalyzer is not None\n"
            "assert a.HBondAnalyzer is not None\n"
            "assert a.BFactorAnalyzer is not None\n"
            "print('OK')",
        )
        assert result.returncode == 0, (
            f"import biostructbenchmark.analysis failed without sklearn:\n"
            f"{result.stderr}"
        )
        assert "OK" in result.stdout

    def test_pca_symbol_none_without_sklearn(self):
        """Without sklearn, PCAAnalyzer must be None (graceful degradation),
        matching the existing guarded-CURVES pattern in the same __init__.
        """
        result = _run_with_blocked_imports(
            ["sklearn"],
            "import biostructbenchmark.analysis as a\n"
            "assert a.PCAAnalyzer is None, f'expected None, got {a.PCAAnalyzer!r}'\n"
            "print('OK')",
        )
        assert result.returncode == 0, result.stderr
        assert "OK" in result.stdout

    def test_analysis_imports_with_sklearn(self):
        """With sklearn present (if installed), PCAAnalyzer must be real."""
        result = _run_with_blocked_imports(
            [],  # nothing blocked
            "try:\n"
            "    import sklearn  # noqa\n"
            "    have = True\n"
            "except ImportError:\n"
            "    have = False\n"
            "import biostructbenchmark.analysis as a\n"
            "assert (a.PCAAnalyzer is None) != have or not have or a.PCAAnalyzer is not None\n"
            "print('OK')",
        )
        # This test is informational when sklearn is absent; the blocked
        # variants above are the load-bearing ones.
        assert result.returncode == 0, result.stderr


class TestVisualizationImportableWithoutOptionalDeps:
    """F11 family: visualization modules must import without the optional
    extras. Pre-fix, pca_plots.py hard-imports seaborn (and analysis.pca ->
    sklearn) and curves_plots.py hard-imports seaborn + networkx at module
    level, so `import biostructbenchmark.visualization.pca_plots` dies with
    ModuleNotFoundError when those extras are not installed.
    """

    def test_pca_plots_imports_without_seaborn(self):
        result = _run_with_blocked_imports(
            ["seaborn"],
            "from biostructbenchmark.visualization.pca_plots import PCAVisualizer\n"
            "print('OK')",
        )
        assert result.returncode == 0, (
            f"pca_plots failed to import without seaborn:\n{result.stderr}"
        )
        assert "OK" in result.stdout

    def test_pca_plots_imports_without_seaborn_or_sklearn(self):
        """pca_plots also hard-imports analysis.pca (sklearn). Both optional
        deps must be guarded for the module to import on a [test]-only env.
        """
        result = _run_with_blocked_imports(
            ["seaborn", "sklearn"],
            "from biostructbenchmark.visualization.pca_plots import PCAVisualizer\n"
            "print('OK')",
        )
        assert result.returncode == 0, (
            f"pca_plots failed to import without seaborn/sklearn:\n{result.stderr}"
        )
        assert "OK" in result.stdout

    def test_pca_visualizer_constructs_without_seaborn(self):
        """Construction must degrade gracefully (skip the seaborn palette);
        only seaborn-specific plots should fail, with an honest message.
        """
        result = _run_with_blocked_imports(
            ["seaborn"],
            "from biostructbenchmark.visualization.pca_plots import PCAVisualizer\n"
            "v = PCAVisualizer()\n"
            "print('OK')",
        )
        assert result.returncode == 0, (
            f"PCAVisualizer() failed without seaborn:\n{result.stderr}"
        )
        assert "OK" in result.stdout

    def test_curves_plots_imports_without_seaborn_and_networkx(self):
        result = _run_with_blocked_imports(
            ["seaborn", "networkx"],
            "from biostructbenchmark.visualization.curves_plots import CurvesVisualizer\n"
            "print('OK')",
        )
        assert result.returncode == 0, (
            f"curves_plots failed to import without seaborn/networkx:\n{result.stderr}"
        )
        assert "OK" in result.stdout

    def test_curves_visualizer_constructs_without_seaborn_and_networkx(self):
        result = _run_with_blocked_imports(
            ["seaborn", "networkx"],
            "from biostructbenchmark.visualization.curves_plots import CurvesVisualizer\n"
            "v = CurvesVisualizer()\n"
            "print('OK')",
        )
        assert result.returncode == 0, (
            f"CurvesVisualizer() failed without seaborn/networkx:\n{result.stderr}"
        )
        assert "OK" in result.stdout