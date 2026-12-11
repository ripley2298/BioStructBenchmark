#!/usr/bin/env python3
"""
Test that BioStructBenchmark's dependencies and modules are importable.

Rewritten per doctrine review 2026-12-10 (finding F11):
- The old version returned True/False from pytest tests, which pytest
  ignores — missing seaborn/networkx "passed" silently. Now: real asserts.
- Core dependencies (pyproject [project.dependencies]) must import;
  optional extras (seaborn, networkx, scikit-learn, py3dmol) are reported,
  not required — the package must work without them (that contract is
  pinned by tests/test_review_fixes_optional_imports.py).
- The phantom modules core.curves_integration / core.curves_visualization
  never existed; the real CURVES+ module is analysis.curves.
"""

import importlib

# Required: mirrors pyproject [project.dependencies]
CORE_DEPENDENCIES = [
    ("BioPython", "Bio"),
    ("NumPy", "numpy"),
    ("Pandas", "pandas"),
    ("Matplotlib", "matplotlib"),
    ("SciPy", "scipy"),
]

# Optional: mirrors pyproject [project.optional-dependencies] extras
OPTIONAL_DEPENDENCIES = [
    ("Seaborn", "seaborn", "visualization"),
    ("NetworkX", "networkx", "dna-analysis"),
    ("scikit-learn", "sklearn", "pca"),
    ("py3Dmol", "py3Dmol", "visualization"),
]

# Modules that must import on a core-only install (all optional heavy
# imports inside them are guarded — see the optional-imports test file).
REQUIRED_MODULES = [
    "biostructbenchmark.core.io",
    "biostructbenchmark.core.alignment",
    "biostructbenchmark.core.metrics",
    "biostructbenchmark.analysis.bfactor",
    "biostructbenchmark.analysis.consensus",
    "biostructbenchmark.analysis.mutations",
    "biostructbenchmark.analysis.secondary",
    "biostructbenchmark.analysis.curves",
    "biostructbenchmark.analysis.pca",
    "biostructbenchmark.analysis.dssr",
    "biostructbenchmark.analysis.hbond",
    "biostructbenchmark.visualization.pca_plots",
    "biostructbenchmark.visualization.curves_plots",
    "biostructbenchmark.visualization.residue_plots",
    "biostructbenchmark.visualization.structure",
    "biostructbenchmark.cli",
    "biostructbenchmark.__main__",
]


def test_core_dependencies_importable():
    """Every pyproject core dependency must import."""
    missing = []
    for name, module_name in CORE_DEPENDENCIES:
        try:
            importlib.import_module(module_name)
        except ImportError:
            missing.append(name)
    assert not missing, (
        f"core dependencies missing: {', '.join(missing)} — "
        "pip install -e '.[test]'"
    )


def test_optional_dependency_report():
    """Optional extras are availability info, never a failure.

    This test asserts the *report* is honest: each optional package is
    either importable or genuinely absent, and the package-level contract
    (importable without them) is checked in test_required_modules_importable
    and tests/test_review_fixes_optional_imports.py.
    """
    report = {}
    for name, module_name, extra in OPTIONAL_DEPENDENCIES:
        try:
            module = importlib.import_module(module_name)
            version = getattr(module, '__version__', 'unknown')
            report[name] = f"installed ({version})"
        except ImportError:
            report[name] = f"not installed (optional extra: {extra})"
    # Informational; the assertion is that the probe ran for all four.
    assert len(report) == len(OPTIONAL_DEPENDENCIES)


def test_required_modules_importable():
    """All real package modules import on a core-only install."""
    failed = {}
    for module_name in REQUIRED_MODULES:
        try:
            importlib.import_module(module_name)
        except Exception as e:  # noqa: BLE001 — report, don't crash the loop
            failed[module_name] = f"{type(e).__name__}: {e}"
    assert not failed, "module import failures:\n" + "\n".join(
        f"  {m}: {err}" for m, err in failed.items()
    )


def test_core_integrations_work():
    """Basic cross-library integration: numpy arrays flow through pandas."""
    import numpy as np
    import pandas as pd

    test_array = np.array([1.0, 2.0, 3.0])
    test_df = pd.DataFrame({'x': test_array})
    assert test_df['x'].sum() == 6.0
    assert test_array.shape == (3,)


if __name__ == "__main__":
    test_core_dependencies_importable()
    test_optional_dependency_report()
    test_required_modules_importable()
    test_core_integrations_work()
    print("dependency check OK")