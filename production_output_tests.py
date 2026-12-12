#!/usr/bin/env python3
"""
Production Output Tests for BioStructBenchmark
Generates demonstration outputs that exercise the full pipeline end-to-end.
All outputs go to tests/outputs/ (gitignored — demonstration artifacts, not
committed evidence).

Honesty rules (doctrine review 2026-12-10, finding F9):
  * Every number in a report is derived from stage results actually computed
    in this run. When a stage did not run or failed, the affected section says
    "not available" — the script never falls back to invented numbers.
  * The PCA/outlier stage and the publication-plot data are SYNTHETIC (fixed
    seed) and are labelled as such wherever they appear.
  * No publication-readiness, reliability or significance claims are made.
  * Stage functions return (ok, payload); payload carries the numbers that
    downstream reports consume.
"""

import sys
import json
import dataclasses
import pandas as pd
import numpy as np
from pathlib import Path
from datetime import datetime
from typing import Dict, List, Optional, Tuple
import traceback

# Add project root to path
PROJECT_ROOT = Path(__file__).parent
sys.path.insert(0, str(PROJECT_ROOT))

from biostructbenchmark import __version__

# Fixed seed for every synthetic/mock dataset in this script, so demo outputs
# are reproducible run-to-run.
RNG_SEED = 42

# Canonical RMSD quality bands — the named scale from biostructbenchmark.cli
# (RMSD_SCALE_ACCURACY; the constant is imported and used below so the two
# cannot drift apart). DNA *positioning* uses the separate, deliberately
# looser RMSD_SCALE_POSITIONING (3/5/8 Å), which is for a different
# quantity and stays distinct.
from biostructbenchmark.cli import RMSD_SCALE_ACCURACY, RMSD_SCALE_POSITIONING  # noqa: E402

RMSD_QUALITY_BANDS: Tuple[Tuple[float, str], ...] = tuple(
    (bound, label) for bound, label in
    zip(RMSD_SCALE_ACCURACY, ('excellent', 'good', 'moderate')))

RMSD_THRESHOLDS_DISPLAY = {
    "excellent": f"< {RMSD_SCALE_ACCURACY[0]} Å",
    "good": f"{RMSD_SCALE_ACCURACY[0]}-{RMSD_SCALE_ACCURACY[1]} Å",
    "moderate": f"{RMSD_SCALE_ACCURACY[1]}-{RMSD_SCALE_ACCURACY[2]} Å",
    "poor": f">= {RMSD_SCALE_ACCURACY[2]} Å",
}


def _quality_label(rmsd: float) -> str:
    """Classify an RMSD value using the canonical quality bands above."""
    for bound, label in RMSD_QUALITY_BANDS:
        if rmsd < bound:
            return label
    return 'poor'


def _json_safe(obj):
    """Recursively convert dataclasses, NumPy scalars/arrays, tuples and Paths
    into JSON-serializable structures.

    numpy.float32/float64 are NOT JSON-serializable; pre-fix versions of this
    script silently dropped batch pairs (and crashed report dumps) on them.
    """
    if dataclasses.is_dataclass(obj) and not isinstance(obj, type):
        obj = dataclasses.asdict(obj)
    if isinstance(obj, np.ndarray):
        return obj.tolist()
    if isinstance(obj, np.floating):
        return float(obj)
    if isinstance(obj, np.integer):
        return int(obj)
    if isinstance(obj, Path):
        return str(obj)
    if isinstance(obj, dict):
        return {k: _json_safe(v) for k, v in obj.items()}
    if isinstance(obj, (list, tuple)):
        return [_json_safe(v) for v in obj]
    return obj


def setup_output_directories():
    """Create organized output directory structure"""
    base_output = PROJECT_ROOT / "tests" / "outputs"

    output_dirs = {
        'base': base_output,
        'single_analysis': base_output / "single_structure_analysis",
        'batch_analysis': base_output / "batch_analysis",
        'pca_analysis': base_output / "pca_outlier_detection",
        'visualization': base_output / "publication_plots",
        'comprehensive_reports': base_output / "comprehensive_reports"
    }

    for dir_path in output_dirs.values():
        dir_path.mkdir(parents=True, exist_ok=True)

    return output_dirs


def test_single_structure_analysis(output_dirs):
    """Generate complete single structure analysis - the core BioStructBenchmark output.

    Returns (ok, payload); payload carries the per-frame numbers and serialized
    metrics for downstream reports.
    """
    print("\n=== SINGLE STRUCTURE ANALYSIS ===")

    try:
        from biostructbenchmark.core.alignment import (
            align_structures_three_frames,
            export_residue_rmsd_csv
        )
        from biostructbenchmark.core.io import get_structure
        from biostructbenchmark.core.metrics import generate_comprehensive_metrics

        # Test structures
        exp_path = PROJECT_ROOT / "tests" / "data" / "proteins_pdb" / "p456_02_experimental.pdb"
        pred_path = PROJECT_ROOT / "tests" / "data" / "proteins_cif" / "p456_02_predicted.cif"

        if not exp_path.exists() or not pred_path.exists():
            print("⚠ Test structures not found")
            return False, None

        output_dir = output_dirs['single_analysis']
        print(f"Generating outputs in: {output_dir}")

        # Load structures
        exp_structure = get_structure(exp_path)
        pred_structure = get_structure(pred_path)

        # Perform three-frame alignment (core BioStructBenchmark feature)
        alignment_results = align_structures_three_frames(exp_structure, pred_structure)
        if not alignment_results:
            raise ValueError("three-frame alignment produced no frames")

        # Generate comprehensive analysis report
        analysis_report = {
            "analysis_metadata": {
                "experimental_structure": str(exp_path),
                "predicted_structure": str(pred_path),
                "analysis_timestamp": datetime.now().isoformat(),
                "biostructbenchmark_version": __version__,
                "analysis_type": "three_frame_alignment"
            },
            "alignment_summary": {},
            "performance_metrics": {},
            "structural_insights": {}
        }

        # Process each alignment frame
        frames_payload = {}
        for frame_name, frame_result in alignment_results.items():
            frame_data = {
                "overall_rmsd": round(float(frame_result.overall_rmsd), 4),
                "aligned_atoms": int(getattr(frame_result, 'aligned_atom_count', 0)),
                "reference_frame": frame_name
            }
            analysis_report["alignment_summary"][frame_name] = frame_data
            frames_payload[frame_name] = {
                "overall_rmsd": float(frame_result.overall_rmsd),
                "aligned_atoms": int(getattr(frame_result, 'aligned_atom_count', 0)),
            }

            # Export per-residue RMSD data
            if hasattr(frame_result, 'residue_rmsds') and frame_result.residue_rmsds:
                csv_path = output_dir / f"rmsd_{frame_name}.csv"
                export_residue_rmsd_csv(frame_result.residue_rmsds, str(csv_path))
                print(f"✓ Generated {csv_path.name}")

        # Generate comprehensive metrics (single-argument API since the F3 fix;
        # StructureMetrics is converted recursively so JSON can hold it)
        try:
            overall_result = alignment_results.get('global', next(iter(alignment_results.values())))
            metrics = generate_comprehensive_metrics(overall_result)
            analysis_report["performance_metrics"] = _json_safe(metrics)
        except Exception as e:
            print(f"⚠ Metrics generation failed: {type(e).__name__}: {e}")
            analysis_report["performance_metrics"] = {
                "status": "unavailable",
                "error": f"{type(e).__name__}: {e}",
            }

        # Add structural insights (labels from the canonical quality bands)
        global_rmsd = float(alignment_results['global'].overall_rmsd)
        dna_rmsd = float(alignment_results.get('dna_centric', alignment_results['global']).overall_rmsd)
        protein_rmsd = float(alignment_results.get('protein_centric', alignment_results['global']).overall_rmsd)

        overall_quality = _quality_label(global_rmsd)
        dna_quality = _quality_label(dna_rmsd)
        protein_quality = _quality_label(protein_rmsd)

        analysis_report["structural_insights"] = {
            "overall_quality": overall_quality,
            "dna_positioning_quality": dna_quality,
            "protein_structure_quality": protein_quality,
            "interpretation": {
                "primary_finding": f"Structure prediction accuracy: {overall_quality}",
                "dna_analysis": f"DNA positioning relative to protein: {dna_quality}",
                "protein_analysis": f"Protein structure accuracy: {protein_quality}"
            },
            "rmsd_thresholds": dict(RMSD_THRESHOLDS_DISPLAY)
        }

        # Save comprehensive analysis report
        report_path = output_dir / "comprehensive_analysis.json"
        with open(report_path, 'w') as f:
            json.dump(analysis_report, f, indent=2)
        print(f"✓ Generated {report_path.name}")

        # Generate summary statistics table (no phantom backbone column:
        # AlignmentResult carries overall RMSD only; per-residue backbone
        # data lives in the exported rmsd_<frame>.csv files)
        summary_df = pd.DataFrame([
            {
                "Analysis_Frame": frame_name.replace('_', ' ').title(),
                "RMSD_Overall": f"{data['overall_rmsd']:.3f} Å",
                "Aligned_Atoms": data['aligned_atoms'],
                "Quality_Assessment": _quality_label(data['overall_rmsd']).title()
            }
            for frame_name, data in analysis_report["alignment_summary"].items()
        ])

        summary_csv_path = output_dir / "alignment_summary.csv"
        summary_df.to_csv(summary_csv_path, index=False)
        print(f"✓ Generated {summary_csv_path.name}")

        return True, {"frames": frames_payload}

    except Exception as e:
        print(f"✗ Single structure analysis failed: {e}")
        traceback.print_exc()
        return False, None


def test_batch_analysis(output_dirs):
    """Generate batch analysis outputs for multiple structure pairs.

    Returns (ok, payload) with the per-pair results and batch statistics.
    """
    print("\n=== BATCH ANALYSIS ===")

    try:
        from biostructbenchmark.core.alignment import align_structures_three_frames
        from biostructbenchmark.core.io import get_structure

        output_dir = output_dirs['batch_analysis']
        print(f"Generating batch analysis in: {output_dir}")

        # Simulate multiple structure pairs (in real use, would process directory)
        test_structures = [
            ("1bom.pdb", "1bom.cif", "1bom"),
            ("p456_02_experimental.pdb", "p456_02_predicted.cif", "p456_02")
        ]

        batch_results = []

        for exp_name, pred_name, pair_id in test_structures:
            exp_path = PROJECT_ROOT / "tests" / "data" / "proteins_pdb" / exp_name
            pred_path = PROJECT_ROOT / "tests" / "data" / "proteins_cif" / pred_name

            if not exp_path.exists() or not pred_path.exists():
                continue

            print(f"Processing {pair_id}...")

            try:
                exp_structure = get_structure(exp_path)
                pred_structure = get_structure(pred_path)
                alignment_results = align_structures_three_frames(exp_structure, pred_structure)

                # Create pair-specific output directory
                pair_dir = output_dir / f"{pair_id}_analysis"
                pair_dir.mkdir(exist_ok=True)

                # Store results for batch summary (float() conversion: the raw
                # values are numpy scalars, which json/pandas reject or mangle)
                pair_result = {
                    "structure_pair": pair_id,
                    "experimental_file": exp_name,
                    "predicted_file": pred_name
                }

                for frame_name, frame_result in alignment_results.items():
                    pair_result[f"{frame_name}_rmsd"] = round(float(frame_result.overall_rmsd), 4)
                    pair_result[f"{frame_name}_atoms"] = int(getattr(frame_result, 'aligned_atom_count', 0))

                batch_results.append(pair_result)

                # Generate individual pair report
                summary_statistics = {
                    frame: {
                        "rmsd": float(result.overall_rmsd),
                        "quality": _quality_label(float(result.overall_rmsd))
                    }
                    for frame, result in alignment_results.items()
                }

                with open(pair_dir / f"{pair_id}_detailed_analysis.json", 'w') as f:
                    json.dump({
                        "pair_id": pair_id,
                        "summary_statistics": _json_safe(summary_statistics)
                    }, f, indent=2)

                global_frame = alignment_results.get('global')
                if global_frame is not None:
                    print(f"  ✓ {pair_id}: Global RMSD = {float(global_frame.overall_rmsd):.3f} Å")

            except Exception as e:
                print(f"  ⚠ {pair_id} failed: {e}")

        # Generate batch summary
        batch_stats = None
        if batch_results:
            batch_df = pd.DataFrame(batch_results)
            batch_csv_path = output_dir / "batch_analysis_summary.csv"
            batch_df.to_csv(batch_csv_path, index=False)
            print(f"✓ Generated {batch_csv_path.name}")

            rmsd_values = [r['global_rmsd'] for r in batch_results if 'global_rmsd' in r]
            batch_stats = {
                "total_structures": len(batch_results),
                "analysis_timestamp": datetime.now().isoformat(),
                "average_global_rmsd": float(np.mean(rmsd_values)) if rmsd_values else None,
                "rmsd_statistics": {
                    "global": {
                        "mean": float(np.mean(rmsd_values)),
                        "std": float(np.std(rmsd_values)),
                        "min": float(np.min(rmsd_values)),
                        "max": float(np.max(rmsd_values))
                    }
                } if rmsd_values else None,
                "quality_distribution": {
                    "excellent": sum(1 for v in rmsd_values if v < 2.0),
                    "good": sum(1 for v in rmsd_values if 2.0 <= v < 3.0),
                    "moderate": sum(1 for v in rmsd_values if 3.0 <= v < 4.5),
                    "poor": sum(1 for v in rmsd_values if v >= 4.5)
                }
            }

            stats_path = output_dir / "batch_statistics.json"
            with open(stats_path, 'w') as f:
                json.dump(batch_stats, f, indent=2)
            print(f"✓ Generated {stats_path.name}")

        else:
            print("⚠ No pairs completed — batch statistics not available")

        return True, {"pairs": batch_results, "stats": batch_stats}

    except Exception as e:
        print(f"✗ Batch analysis failed: {e}")
        traceback.print_exc()
        return False, None


def test_pca_analysis(output_dirs):
    """PCA outlier detection on a labelled SYNTHETIC dataset.

    The per-residue RMSD profiles below are synthetic (fixed seed): this stage
    demonstrates the PCA/outlier-detection pipeline, not real findings. It uses
    the real ingestion API (add_structure_comparison takes ResidueRMSD lists —
    the pre-fix version passed a dict of hand-written summary numbers to
    perform_structure_pca, which could never have worked).

    Returns (ok, payload).
    """
    print("\n=== PCA OUTLIER DETECTION ===")
    print(f"⚠ This stage runs on a SYNTHETIC mock dataset (seed {RNG_SEED}) — demonstration only")

    try:
        from biostructbenchmark.analysis.pca import PCAAnalyzer
        from biostructbenchmark.core.alignment import ResidueRMSD
        from biostructbenchmark.visualization.pca_plots import PCAVisualizer

        output_dir = output_dirs['pca_analysis']
        print(f"Generating outputs in: {output_dir}")

        rng = np.random.default_rng(RNG_SEED)

        # Synthetic per-residue RMSD profiles: (mean, std, n_residues)
        synthetic_profiles = {
            'p456_02_like': {'protein': (1.1, 0.4, 50), 'dna': (1.3, 0.5, 10)},
            '1bom_like': {'protein': (0.9, 0.3, 40), 'dna': (1.0, 0.4, 8)},
            'outlier_case': {'protein': (4.2, 1.0, 45), 'dna': (4.6, 1.2, 10)},
            'high_quality': {'protein': (0.8, 0.2, 55), 'dna': (0.9, 0.3, 10)},
            'moderate_quality': {'protein': (2.2, 0.7, 60), 'dna': (2.5, 0.8, 12)},
        }

        analyzer = PCAAnalyzer()
        for sid, prof in synthetic_profiles.items():
            residue_rmsds = []
            for molecule, (mean, scale, n) in prof.items():
                for i in range(1, n + 1):
                    residue_rmsds.append(ResidueRMSD(
                        residue_id=f'{sid[:3].upper()}_{molecule}_{i}',
                        residue_type='ALA' if molecule == 'protein' else 'DG',
                        chain_id='A' if molecule == 'protein' else 'B',
                        position=i,
                        rmsd=float(max(0.05, rng.normal(mean, scale))),
                        atom_count=4 if molecule == 'protein' else 12,
                        molecule_type=molecule,
                    ))
            analyzer.add_structure_comparison(sid, residue_rmsds)

        pca_result = analyzer.perform_structure_pca()
        outliers = analyzer.identify_structure_outliers(pca_result)

        structure_ids = list(synthetic_profiles.keys())

        # Create PCA visualizations (matplotlib-only plots always work; the
        # outlier heatmap needs seaborn — degrade honestly if absent)
        visualizer = PCAVisualizer()
        skipped_plots = None
        try:
            plot_files = visualizer.create_pca_summary_plots(
                pca_result, structure_ids, outliers, output_dir
            )
        except ImportError as e:
            skipped_plots = str(e)
            print(f"⚠ Some PCA plots skipped: {e}")
            plot_files = {p.stem: p for p in sorted(output_dir.glob('*.png'))}

        print(f"✓ Generated PCA plots: {sorted(plot_files.keys())}")

        # Generate PCA analysis report
        pca_report = {
            "analysis_metadata": {
                "analysis_type": "structure_outlier_detection",
                "timestamp": datetime.now().isoformat(),
                "total_structures": len(structure_ids),
                "biostructbenchmark_version": __version__,
                "data_provenance": (
                    "SYNTHETIC_MOCK_DATA — per-residue RMSD profiles drawn from "
                    f"fixed-seed ({RNG_SEED}) normal distributions; demonstrates the "
                    "pipeline only and is not evidence about real structures"
                ),
            },
            "plots_generated": sorted(plot_files.keys()),
            "plots_skipped_reason": skipped_plots,
            "pca_results": {
                "explained_variance_ratio": [float(v) for v in pca_result.explained_variance_ratio],
                "cumulative_variance": [float(v) for v in pca_result.cumulative_variance],
                "n_components": len(pca_result.explained_variance_ratio)
            },
            "outlier_detection": {
                "total_outliers": len(outliers),
                "note": "computed on synthetic data — see data_provenance",
                "outlier_details": [
                    {
                        "structure_id": o.structure_id,
                        "outlier_type": o.outlier_type,
                        "outlier_score": round(float(o.outlier_score), 4),
                        "contributing_features": list(o.contributing_features[:3]) if o.contributing_features else []
                    }
                    for o in outliers
                ]
            },
            "interpretation": {
                "primary_variance_source": f"PC1 explains {float(pca_result.explained_variance_ratio[0]):.1%} of variance (synthetic data)",
                "outlier_summary": f"Detected {len([o for o in outliers if o.outlier_type == 'extreme'])} extreme outliers (synthetic data)",
                "quality_assessment": "not assessed — dataset is synthetic; no claims about real structures are made"
            }
        }

        report_path = output_dir / "pca_outlier_report.json"
        with open(report_path, 'w') as f:
            json.dump(pca_report, f, indent=2)
        print(f"✓ Generated {report_path.name}")

        return True, {
            "n_structures": len(structure_ids),
            "n_outliers": len(outliers),
            "synthetic": True,
        }

    except Exception as e:
        print(f"✗ PCA analysis failed: {e}")
        traceback.print_exc()
        return False, None


def test_visualization_outputs(output_dirs):
    """Generate publication-style visualization outputs (synthetic plot data).

    Returns (ok, payload).
    """
    print("\n=== PUBLICATION VISUALIZATIONS ===")
    print(f"⚠ Plot data is SYNTHETIC (mock RMSD/B-factor values, seed {RNG_SEED}) over the real 1bom pair")

    try:
        # Real module home (the pre-fix import targeted a phantom
        # `biostructbenchmark.visualization.plots` module)
        from biostructbenchmark.visualization.residue_plots import create_publication_report
        from biostructbenchmark.visualization.structure import StructureVisualizer
        from biostructbenchmark.core.alignment import ResidueRMSD
        from biostructbenchmark.analysis.bfactor import BFactorComparison
        import matplotlib
        matplotlib.use('Agg')

        output_dir = output_dirs['visualization']
        print(f"Generating visualizations in: {output_dir}")

        rng = np.random.default_rng(RNG_SEED)

        # Synthetic mock RMSD data (fixed seed — reproducible demo)
        mock_rmsd_data = [
            ResidueRMSD(f'A{i}_ALA', 'ALA', 'A', i, float(rng.normal(1.5, 0.8)), 4, 'protein')
            for i in range(1, 21)
        ] + [
            ResidueRMSD(f'B{i}_A', 'A', 'B', i, float(rng.normal(2.1, 1.2)), 12, 'dna')
            for i in range(1, 11)
        ]

        # Real BFactorComparison dataclass (the pre-fix anonymous type() mock
        # had drifted from the schema — e.g. confidence on a 0-1 scale while
        # the documented field is pLDDT 0-100).
        mock_bfactor_data = []
        for i in range(1, 31):
            exp_b = float(max(5.0, rng.normal(25.0, 10.0)))
            plddt = float(rng.uniform(40.0, 95.0))
            mock_bfactor_data.append(BFactorComparison(
                residue_id=f'A:{i}',
                chain_id='A',
                position=i,
                experimental_bfactor=exp_b,
                predicted_confidence=plddt,
                difference=plddt - exp_b,
            ))

        # Prepare data for publication report
        analysis_results = {
            'rmsd': mock_rmsd_data,
            'bfactor': mock_bfactor_data
        }

        # Generate publication report
        plot_paths = create_publication_report(analysis_results, output_dir)

        for plot_name, path in plot_paths.items():
            if path.exists():
                print(f"✓ Generated {plot_name}: {path.name}")

        # Generate structure visualization (real 1bom pair)
        exp_path = PROJECT_ROOT / "tests" / "data" / "proteins_pdb" / "1bom.pdb"
        pred_path = PROJECT_ROOT / "tests" / "data" / "proteins_cif" / "1bom.cif"

        n_structure_outputs = 0
        if exp_path.exists() and pred_path.exists():
            visualizer = StructureVisualizer()

            # Create structure alignment visualization
            visualizer.visualize_alignment(
                exp_path, pred_path, mock_rmsd_data[:10],
                output_dir / "structure_alignment_comparison.png"
            )
            n_structure_outputs += 1
            print("✓ Generated structure_alignment_comparison.png")

            # Generate comprehensive structure report
            visualizer.create_report(exp_path, pred_path, mock_rmsd_data[:10], output_dir / "structure_report")
            n_structure_outputs += 1
            print("✓ Generated structure_report/ directory")

        return True, {
            "n_plots": len(plot_paths) + n_structure_outputs,
            "synthetic_plot_data": True,
        }

    except Exception as e:
        print(f"✗ Visualization generation failed: {e}")
        traceback.print_exc()
        return False, None


def test_comprehensive_reports(output_dirs, collected=None):
    """Generate final reports that integrate the upstream stage results.

    Args:
        output_dirs: mapping of stage name -> output directory
        collected:   {stage_name: payload-or-None} from the upstream stages.
                     Sections whose payload is missing say "not available" —
                     this script never invents numbers to fill a gap.

    Returns (ok, payload).
    """
    print("\n=== COMPREHENSIVE FINAL REPORTS ===")

    try:
        output_dir = output_dirs['comprehensive_reports']
        print(f"Generating comprehensive reports in: {output_dir}")

        collected = collected or {}
        single = collected.get('single_analysis') or {}
        batch = collected.get('batch_analysis') or {}
        pca = collected.get('pca_analysis') or {}

        frames = single.get('frames') or {}
        single_global = frames.get('global', {}).get('overall_rmsd')
        batch_stats = batch.get('stats')
        batch_mean = batch_stats.get('average_global_rmsd') if batch_stats else None
        n_pairs = batch_stats.get('total_structures') if batch_stats else None
        pca_n = pca.get('n_structures')
        pca_outliers = pca.get('n_outliers')

        # Machine-readable derived numbers (None => not available)
        performance_summary = {
            "single_global_rmsd": single_global,
            "batch_mean_global_rmsd": batch_mean,
            "n_pairs": n_pairs,
            "pca_structures": pca_n,
            "pca_n_outliers": pca_outliers,
            "pca_synthetic_dataset": pca.get('synthetic'),
        }

        key_findings = []
        if single_global is not None:
            key_findings.append(
                f"Single-pair global-frame RMSD (p456_02): {single_global:.2f} Å "
                f"({_quality_label(single_global)})"
            )
        else:
            key_findings.append("Single-pair analysis: not available (stage did not run or failed)")

        if batch_mean is not None:
            key_findings.append(
                f"Batch mean global RMSD over {n_pairs} pair(s): {batch_mean:.2f} Å "
                f"({_quality_label(batch_mean)})"
            )
        else:
            key_findings.append("Batch statistics: not available (stage did not run or failed)")

        if pca_n is not None:
            key_findings.append(
                f"PCA outlier detection ran on SYNTHETIC data ({pca_n} mock structures, "
                f"{pca_outliers} flagged) — demonstrates the pipeline, not real accuracy"
            )
        else:
            key_findings.append("PCA stage: not available (stage did not run or failed)")

        # Generate Executive Summary Report
        executive_summary = {
            "project_title": "BioStructBenchmark Analysis Report",
            "analysis_date": datetime.now().strftime("%B %d, %Y"),
            "report_version": __version__,
            "data_provenance": {
                "single_structure_analysis": "measured — real structure pair from tests/data (p456_02)",
                "batch_analysis": "measured — real structure pairs from tests/data (1bom, p456_02)",
                "pca_analysis": f"SYNTHETIC — mock dataset (fixed seed {RNG_SEED}); pipeline demonstration only",
                "visualization": "synthetic mock plot data over the real 1bom pair",
            },
            "performance_summary": performance_summary,
            "key_findings": key_findings,
            "analysis_scope": {
                "structure_pairs_with_results": n_pairs if n_pairs is not None else (1 if single_global is not None else 0),
                "analysis_types": ["Multi-frame alignment", "PCA outlier detection (synthetic)", "Statistical summary"],
                "metrics_computed": ["RMSD", "Per-residue accuracy", "Error decomposition", "Principal components (synthetic)"]
            },
            "methodology": {
                "alignment_approach": "Three-frame reference alignment (Global, DNA-centric, Protein-centric)",
                "quality_thresholds": dict(RMSD_THRESHOLDS_DISPLAY),
                "quality_scale_note": (
                    "Matches biostructbenchmark.cli.interpret_dna_accuracy (the RMSD scale used "
                    "for CLI reports). DNA positioning uses a separate, looser scale (3/5/8 Å) "
                    "in cli.interpret_dna_positioning because interface placement errors run larger."
                )
            }
        }

        # Save executive summary
        exec_path = output_dir / "executive_summary.json"
        with open(exec_path, 'w') as f:
            json.dump(executive_summary, f, indent=2)
        print(f"✓ Generated {exec_path.name}")

        # Generate detailed technical report
        technical_report = {
            "technical_details": {
                "software_version": f"BioStructBenchmark v{__version__}",
                "analysis_pipeline": [
                    "Structure loading and validation",
                    "Three-frame alignment computation",
                    "Per-residue RMSD calculation",
                    "Statistical summary of computed results",
                    "PCA-based outlier detection (synthetic demonstration data)",
                    "Visualization output generation"
                ],
                "computational_environment": {
                    "python_version": sys.version.split()[0],
                    "platform": sys.platform,
                    "key_dependencies": ["BioPython", "NumPy", "Pandas", "Matplotlib", "Scikit-learn"]
                }
            },
            "detailed_results": {
                "alignment_statistics": (batch_stats.get("rmsd_statistics")
                                          if batch_stats and batch_stats.get("rmsd_statistics")
                                          else {"status": "not available (batch stage did not run or failed)"}),
                "quality_distribution": (batch_stats.get("quality_distribution")
                                          if batch_stats
                                          else {"status": "not available (batch stage did not run or failed)"})
            },
            "validation_results": {
                "cross_validation": "not performed by this script",
                "statistical_significance": "not assessed — no significance testing is performed here",
                "reproducibility": (f"synthetic datasets use a fixed RNG seed ({RNG_SEED}); "
                                     "structure alignment is deterministic for identical library versions")
            }
        }

        tech_path = output_dir / "technical_report.json"
        with open(tech_path, 'w') as f:
            json.dump(technical_report, f, indent=2)
        print(f"✓ Generated {tech_path.name}")

        # Final output inventory — scanned from what actually exists on disk
        generated_outputs = {}
        for name, d in output_dirs.items():
            if isinstance(d, Path) and d.exists():
                files = sorted(str(p.relative_to(d)) for p in d.rglob('*') if p.is_file())
                if files:
                    generated_outputs[name] = files
        total_files = sum(len(v) for v in generated_outputs.values())
        stages_with_results = sum(
            1 for k in ('single_analysis', 'batch_analysis', 'pca_analysis', 'visualization')
            if collected.get(k)
        )

        output_inventory = {
            "generated_outputs": generated_outputs,
            "total_files_generated": total_files,
            "stages_with_results": f"{stages_with_results}/4",
            "caveats": [
                "tests/outputs/ is gitignored: these are demonstration artifacts, not committed evidence.",
                f"PCA/outlier outputs derive from a SYNTHETIC mock dataset (seed {RNG_SEED}).",
                "No statistical significance testing is performed by this script.",
                "The batch stage covers only the pairs shipped in tests/data — this is a demo, not a benchmark.",
            ]
        }

        inventory_path = output_dir / "output_inventory.json"
        with open(inventory_path, 'w') as f:
            json.dump(output_inventory, f, indent=2)
        print(f"✓ Generated {inventory_path.name}")

        # Generate user-friendly HTML summary (all values derived above)
        def _fmt(value, fmt_spec=".2f"):
            return format(value, fmt_spec) if isinstance(value, (int, float)) else "not available"

        result_rows = []
        if batch_mean is not None:
            result_rows.append(
                f"<tr><td>Batch mean global RMSD ({n_pairs} pairs)</td>"
                f"<td>{_fmt(batch_mean)} Å</td><td>{_quality_label(batch_mean).title()}</td></tr>"
            )
        if single_global is not None:
            result_rows.append(
                f"<tr><td>Single-pair global RMSD (p456_02)</td>"
                f"<td>{_fmt(single_global)} Å</td><td>{_quality_label(single_global).title()}</td></tr>"
            )
        if not result_rows:
            result_rows.append("<tr><td>Alignment results</td><td>not available</td><td>—</td></tr>")

        if batch_stats and batch_stats.get("quality_distribution"):
            qd = batch_stats["quality_distribution"]
            quality_html = (
                f"<li>Excellent (&lt; 2.0 Å): {qd.get('excellent', 0)} structures</li>"
                f"<li>Good (2.0-3.0 Å): {qd.get('good', 0)} structures</li>"
                f"<li>Moderate (3.0-4.5 Å): {qd.get('moderate', 0)} structures</li>"
                f"<li>Poor (&ge; 4.5 Å): {qd.get('poor', 0)} structures</li>"
            )
        else:
            quality_html = "<li>not available (batch stage did not run or failed)</li>"

        findings_html = ''.join(f"<li>{finding}</li>" for finding in key_findings)

        html_report = f"""
<!DOCTYPE html>
<html>
<head>
    <title>BioStructBenchmark Analysis Report</title>
    <style>
        body {{ font-family: Arial, sans-serif; margin: 40px; line-height: 1.6; }}
        .header {{ background: #2E86AB; color: white; padding: 20px; border-radius: 8px; }}
        .section {{ margin: 20px 0; padding: 20px; border: 1px solid #ddd; border-radius: 5px; }}
        .metric {{ background: #f5f5f5; padding: 10px; margin: 10px 0; border-left: 4px solid #2E86AB; }}
        .caveat {{ background: #fff8e1; padding: 10px; margin: 10px 0; border-left: 4px solid #ffc107; }}
        .excellent {{ color: #28a745; }}
        .good {{ color: #17a2b8; }}
        .moderate {{ color: #ffc107; }}
        .poor {{ color: #dc3545; }}
        table {{ width: 100%; border-collapse: collapse; margin: 15px 0; }}
        th, td {{ border: 1px solid #ddd; padding: 8px; text-align: left; }}
        th {{ background-color: #f2f2f2; }}
    </style>
</head>
<body>
    <div class="header">
        <h1>BioStructBenchmark Analysis Report</h1>
        <p>Structural comparison pipeline demonstration</p>
        <p><strong>Version:</strong> BioStructBenchmark v{__version__} &nbsp;
           <strong>Date:</strong> {datetime.now().strftime("%B %d, %Y at %I:%M %p")}</p>
    </div>

    <div class="section">
        <h2>Executive Summary</h2>
        <ul>{findings_html}</ul>
    </div>

    <div class="section">
        <h2>Analysis Results</h2>
        <table>
            <tr><th>Metric</th><th>Value</th><th>Quality</th></tr>
            {''.join(result_rows)}
        </table>
    </div>

    <div class="section">
        <h2>Quality Distribution (batch pairs)</h2>
        <ul>{quality_html}</ul>
    </div>

    <div class="section">
        <h2>Generated Outputs</h2>
        <p>{total_files} file(s) across {len(generated_outputs)} output director(ies);
           upstream stages with results: {stages_with_results}/4.</p>
        <ul>
            <li>Single structure analysis reports (JSON, per-residue CSV)</li>
            <li>Batch analysis summaries</li>
            <li>PCA outlier detection results (synthetic data)</li>
            <li>Visualization outputs (synthetic plot data)</li>
        </ul>
    </div>

    <div class="section">
        <h2>Caveats</h2>
        <div class="caveat">PCA/outlier-detection outputs derive from a SYNTHETIC mock dataset
        (fixed seed {RNG_SEED}); they demonstrate the pipeline and are not evidence about real structures.</div>
        <div class="caveat">No statistical significance testing is performed by this script.</div>
        <div class="caveat">The batch stage covers only the structure pairs shipped in tests/data —
        this is a demonstration, not a benchmark.</div>
        <div class="caveat">tests/outputs/ is gitignored: these are local demonstration artifacts.</div>
    </div>
</body>
</html>
"""

        html_path = output_dir / "analysis_summary.html"
        with open(html_path, 'w') as f:
            f.write(html_report)
        print(f"✓ Generated {html_path.name}")

        return True, {"n_reports": 3, "total_files_generated": total_files}

    except Exception as e:
        print(f"✗ Comprehensive reports failed: {e}")
        traceback.print_exc()
        return False, None


def main():
    """Run production output tests"""
    print("BioStructBenchmark Production Output Tests")
    print("=" * 50)
    print("Generating demonstration outputs in tests/outputs/ (gitignored)")

    # Setup output directories
    output_dirs = setup_output_directories()
    print(f"Base output directory: {output_dirs['base']}")

    # Run all stages, collecting their payloads for the final reports
    stage_fns = [
        ('single_analysis', test_single_structure_analysis),
        ('batch_analysis', test_batch_analysis),
        ('pca_analysis', test_pca_analysis),
        ('visualization', test_visualization_outputs),
    ]

    results = {}
    collected = {}
    for name, fn in stage_fns:
        outcome = fn(output_dirs)
        ok, payload = outcome if isinstance(outcome, tuple) else (bool(outcome), None)
        results[name] = ok
        collected[name] = payload

    comp_outcome = test_comprehensive_reports(output_dirs, collected)
    results['comprehensive_reports'] = comp_outcome[0] if isinstance(comp_outcome, tuple) else bool(comp_outcome)

    # Summary
    print("\n" + "=" * 50)
    print("PRODUCTION OUTPUT TEST SUMMARY")
    print("=" * 50)

    passed = sum(1 for r in results.values() if r)
    total = len(results)

    for test_name, result in results.items():
        status = "✓ PASS" if result else "✗ FAIL"
        print(f"{test_name:25} {status}")

    print(f"\nOverall Success Rate: {passed}/{total} ({passed/total*100:.1f}%)")

    if passed == total:
        print("\n🎉 All production outputs generated successfully!")
        print(f"📁 Check outputs in: {output_dirs['base']}")
        print("\n📋 Reminder: these are demonstration artifacts (gitignored).")
        print("   Reports contain no claims beyond what this run actually computed,")
        print("   and synthetic sections are labelled as such.")
    else:
        print(f"\n⚠ {total-passed} test(s) failed - check logs above")

    return passed == total


if __name__ == "__main__":
    success = main()
    sys.exit(0 if success else 1)