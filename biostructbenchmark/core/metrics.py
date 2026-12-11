"""Error decomposition and analysis metrics"""

import numpy as np
from typing import List, Optional, Tuple, Dict
from dataclasses import dataclass
from biostructbenchmark.core.alignment import ResidueRMSD, AlignmentResult


@dataclass
class ErrorComponents:
    """Container for decomposed structural errors.

    Decomposition of the superimposition transform that maps the predicted
    structure onto the observed one (see AlignmentResult.rotation_matrix /
    translation_vector, filled from the fitted Superimposer.rotran).

    Note:
        There is deliberately no ``orientation_error`` field. An earlier
        version reported ``rotation_angle * 0.1`` as an "Angstrom-like"
        orientation error; no such conversion exists, and exporting it beside
        real Å values made fabricated numbers indistinguishable from measured
        ones. Rotation is reported as an angle (degrees), translation as a
        length (Å); converting between them is not meaningful without a
        radius/lever arm.
    """
    translation_error: float  # Å — magnitude of the fitted translation
    total_error: float        # Å — overall (atom-weighted) RMSD
    translation_vector: np.ndarray
    rotation_angle: float     # degrees — rotation part of the fitted transform


@dataclass
class StructureMetrics:
    """Comprehensive structure comparison metrics"""
    overall_rmsd: float
    protein_rmsd: Optional[float]  # atom-weighted RMSD over protein residues; None if no protein residues
    dna_rmsd: Optional[float]      # atom-weighted RMSD over DNA bases; None if no DNA bases
    error_components: ErrorComponents
    residue_error_stats: Dict[str, float]
    worst_residues: List[Tuple[str, float]]  # (residue_id, rmsd)
    best_residues: List[Tuple[str, float]]


def decompose_structural_error(alignment_result: AlignmentResult) -> ErrorComponents:
    """
    Decompose the superimposition transform into translation and rotation
    components.

    The components describe the fit itself: how much translation (Å) and
    rotation (degrees) were applied to map the predicted structure onto the
    observed one. They are properties of the alignment, not additional error
    measurements, and are reported in their native units.

    Args:
        alignment_result: Results from structure alignment. Must carry the
            fitted transform (rotation_matrix / translation_vector from the
            Superimposer.rotran); identity/zero placeholders would report a
            zero-error fit.

    Returns:
        ErrorComponents with translation_error (Å), rotation_angle (degrees),
        total_error (overall RMSD, Å) and the translation vector.
    """

    # Extract transformation components
    rotation_matrix = alignment_result.rotation_matrix
    translation_vector = alignment_result.translation_vector

    # Calculate translation error magnitude
    translation_error = np.linalg.norm(translation_vector)

    # Calculate rotation angle from rotation matrix
    # Using Rodrigues' rotation formula: trace(R) = 1 + 2*cos(θ)
    trace_r = np.trace(rotation_matrix)
    rotation_angle = np.arccos(np.clip((trace_r - 1) / 2, -1, 1))

    # Convert to degrees
    rotation_angle_deg = np.degrees(rotation_angle)

    return ErrorComponents(
        translation_error=translation_error,
        total_error=alignment_result.overall_rmsd,
        translation_vector=translation_vector,
        rotation_angle=rotation_angle_deg
    )


def calculate_residue_statistics(residue_rmsds: List[ResidueRMSD]) -> Dict[str, float]:
    """
    Calculate statistical summary of per-residue RMSDs.
    
    Args:
        residue_rmsds: List of per-residue RMSD values
        
    Returns:
        Dictionary with statistical measures
    """
    if not residue_rmsds:
        return {}
    
    rmsd_values = [r.rmsd for r in residue_rmsds]
    
    return {
        'mean_rmsd': np.mean(rmsd_values),
        'median_rmsd': np.median(rmsd_values),
        'std_rmsd': np.std(rmsd_values),
        'min_rmsd': np.min(rmsd_values),
        'max_rmsd': np.max(rmsd_values),
        'q25_rmsd': np.percentile(rmsd_values, 25),
        'q75_rmsd': np.percentile(rmsd_values, 75),
        'rmsd_range': np.max(rmsd_values) - np.min(rmsd_values)
    }


def identify_outlier_residues(residue_rmsds: List[ResidueRMSD], 
                            n_worst: int = 5, 
                            n_best: int = 5) -> Tuple[List[Tuple[str, float]], List[Tuple[str, float]]]:
    """
    Identify the best and worst residues by RMSD.
    
    Args:
        residue_rmsds: List of per-residue RMSD values
        n_worst: Number of worst residues to return
        n_best: Number of best residues to return
        
    Returns:
        Tuple of (worst_residues, best_residues) as (residue_id, rmsd) pairs
    """
    if not residue_rmsds:
        return [], []
    
    # Sort by RMSD
    sorted_residues = sorted(residue_rmsds, key=lambda x: x.rmsd)
    
    # Get best and worst
    best_residues = [(r.residue_id, r.rmsd) for r in sorted_residues[:n_best]]
    worst_residues = [(r.residue_id, r.rmsd) for r in sorted_residues[-n_worst:]]
    worst_residues.reverse()  # Worst first
    
    return worst_residues, best_residues


def calculate_molecule_specific_rmsd(residue_rmsds: List[ResidueRMSD]) -> Tuple[Optional[float], Optional[float]]:
    """
    Calculate separate RMSD values for protein and DNA components.

    Uses the same atom-weighted estimator as the overall RMSD
    (sqrt(Σ nᵢ·rmsdᵢ² / Σ nᵢ)), so the molecule-specific values are
    comparable with it. An earlier version exported the unweighted mean of
    per-residue RMSDs under the name "RMSD" — a different estimator that
    over-weights small residues.

    Args:
        residue_rmsds: List of per-residue RMSD values

    Returns:
        Tuple of (protein_rmsd, dna_rmsd). Either is None when the
        corresponding population is empty — a molecule that is absent is
        reported as absent, never as 0.0 (which would read as "perfectly
        predicted").
    """
    protein_residues = [r for r in residue_rmsds if r.molecule_type == 'protein']
    dna_bases = [r for r in residue_rmsds if r.molecule_type == 'dna']

    def _weighted_rmsd(units: List[ResidueRMSD]) -> Optional[float]:
        total_atoms = sum(r.atom_count for r in units)
        if total_atoms == 0:
            return None
        total_sq_diff = sum(r.atom_count * (r.rmsd ** 2) for r in units)
        return float(np.sqrt(total_sq_diff / total_atoms))

    return _weighted_rmsd(protein_residues), _weighted_rmsd(dna_bases)


def generate_comprehensive_metrics(alignment_result: AlignmentResult) -> StructureMetrics:
    """
    Generate comprehensive structural comparison metrics.
    
    Args:
        alignment_result: Results from structure alignment
        
    Returns:
        StructureMetrics with all calculated metrics
    """
    # Decompose errors
    error_components = decompose_structural_error(alignment_result)
    
    # Calculate residue statistics
    residue_stats = calculate_residue_statistics(alignment_result.residue_rmsds)
    
    # Identify outliers
    worst_residues, best_residues = identify_outlier_residues(alignment_result.residue_rmsds)
    
    # Calculate molecule-specific RMSDs
    protein_rmsd, dna_rmsd = calculate_molecule_specific_rmsd(alignment_result.residue_rmsds)
    
    return StructureMetrics(
        overall_rmsd=alignment_result.overall_rmsd,
        protein_rmsd=protein_rmsd,
        dna_rmsd=dna_rmsd,
        error_components=error_components,
        residue_error_stats=residue_stats,
        worst_residues=worst_residues,
        best_residues=best_residues
    )


def _fmt_opt(value: Optional[float], spec: str = ".3f") -> str:
    """Format an optional value, or N/A when undefined (None)."""
    return "N/A" if value is None else format(value, spec)


def print_metrics_summary(metrics: StructureMetrics) -> None:
    """Print a formatted summary of structure metrics."""
    print("\n" + "="*50)
    print("STRUCTURE COMPARISON METRICS")
    print("="*50)

    print(f"\nOverall RMSD: {metrics.overall_rmsd:.3f} Å")
    print(f"Protein RMSD: {_fmt_opt(metrics.protein_rmsd)} Å")
    print(f"DNA RMSD: {_fmt_opt(metrics.dna_rmsd)} Å")

    print(f"\nSuperimposition fit (transform applied to predicted structure):")
    print(f"  Translation: {metrics.error_components.translation_error:.3f} Å")
    print(f"  Rotation angle: {metrics.error_components.rotation_angle:.1f}°")
    
    if metrics.residue_error_stats:
        stats = metrics.residue_error_stats
        print(f"\nResidue RMSD Statistics:")
        print(f"  Mean: {stats['mean_rmsd']:.3f} Å")
        print(f"  Median: {stats['median_rmsd']:.3f} Å")
        print(f"  Std Dev: {stats['std_rmsd']:.3f} Å")
        print(f"  Range: {stats['min_rmsd']:.3f} - {stats['max_rmsd']:.3f} Å")
    
    print(f"\nWorst Residues (by RMSD):")
    for residue_id, rmsd in metrics.worst_residues:
        print(f"  {residue_id}: {rmsd:.3f} Å")
    
    print(f"\nBest Residues (by RMSD):")
    for residue_id, rmsd in metrics.best_residues:
        print(f"  {residue_id}: {rmsd:.3f} Å")


def export_metrics_csv(metrics: StructureMetrics, output_path: str) -> None:
    """Export comprehensive metrics to CSV file."""
    import csv
    
    with open(output_path, 'w', newline='') as csvfile:
        writer = csv.writer(csvfile)
        
        # Write header and basic metrics
        writer.writerow(['Metric', 'Value', 'Unit'])
        writer.writerow(['Overall RMSD', f"{metrics.overall_rmsd:.3f}", 'Å'])
        writer.writerow(['Protein RMSD', _fmt_opt(metrics.protein_rmsd), 'Å'])
        writer.writerow(['DNA RMSD', _fmt_opt(metrics.dna_rmsd), 'Å'])
        writer.writerow(['Superimposition Translation', f"{metrics.error_components.translation_error:.3f}", 'Å'])
        writer.writerow(['Superimposition Rotation Angle', f"{metrics.error_components.rotation_angle:.1f}", '°'])
        
        # Write residue statistics
        if metrics.residue_error_stats:
            writer.writerow([])
            writer.writerow(['Residue Statistics', '', ''])
            for stat, value in metrics.residue_error_stats.items():
                writer.writerow([stat, f"{value:.3f}", 'Å'])
        
        # Write outliers
        writer.writerow([])
        writer.writerow(['Worst Residues', '', ''])
        for residue_id, rmsd in metrics.worst_residues:
            writer.writerow([residue_id, f"{rmsd:.3f}", 'Å'])
        
        writer.writerow([])
        writer.writerow(['Best Residues', '', ''])
        for residue_id, rmsd in metrics.best_residues:
            writer.writerow([residue_id, f"{rmsd:.3f}", 'Å'])