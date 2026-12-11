"""
biostructbenchmark/cli.py
Command-line interface for BioStructBenchmark with multi-frame alignment support
"""

import argparse
import sys
import os
from pathlib import Path
from typing import List, Tuple, Optional, Dict
import json
import csv
from datetime import datetime


def validate_path(path_str: str, must_exist: bool = False, 
                 allow_directory: bool = False) -> Path:
    """
    Validate and convert path string to Path object
    
    Args:
        path_str: Path string to validate
        must_exist: Whether path must exist
        allow_directory: Whether directories are allowed
        
    Returns:
        Validated Path object
        
    Raises:
        argparse.ArgumentTypeError: If validation fails
    """
    path = Path(path_str)
    
    if must_exist and not path.exists():
        raise argparse.ArgumentTypeError(f"Path does not exist: {path}")
    
    if path.exists() and not allow_directory and path.is_dir():
        raise argparse.ArgumentTypeError(f"Expected file, got directory: {path}")
    
    return path


def validate_file_path(path_str: str) -> Path:
    """Legacy validator for backward compatibility"""
    return validate_path(path_str, must_exist=True, allow_directory=False)


def get_version() -> str:
    """Get package version.

    Order: installed-distribution metadata (importlib.metadata) -> the
    package's ``__version__`` -> reading ``__init__.py`` -> ``'0.0.0'``
    (honest unknown). The previous final fallback returned a hardcoded
    version number that does not exist (the package is 0.0.1) — a
    fabricated version string (review finding F18 family).
    """
    try:
        from importlib.metadata import version as _meta_version, PackageNotFoundError
        try:
            return _meta_version('biostructbenchmark')
        except PackageNotFoundError:
            pass
    except ImportError:  # Python < 3.8 (not supported, but never crash)
        pass

    try:
        # Try to import from package
        import biostructbenchmark
        if hasattr(biostructbenchmark, '__version__'):
            return biostructbenchmark.__version__
    except ImportError:
        pass

    # Fallback to reading from file
    try:
        init_file = Path(__file__).parent / "__init__.py"
        if init_file.exists():
            with open(init_file, 'r') as f:
                for line in f:
                    if line.startswith("__version__"):
                        return line.split("=")[1].strip().strip('"\'')
    except Exception:
        pass

    return "0.0.0"  # Honest unknown — never a plausible-looking fabrication


def find_structure_files(directory: Path) -> List[Path]:
    """Find all structure files (PDB/CIF) in directory"""
    structure_extensions = {'.pdb', '.cif', '.mmcif', '.ent'}
    files = []
    
    for ext in structure_extensions:
        files.extend(directory.glob(f'*{ext}'))
        files.extend(directory.glob(f'*{ext.upper()}'))
    
    return sorted(files)


def create_argument_parser() -> argparse.ArgumentParser:
    """Create comprehensive argument parser with multi-frame alignment options"""
    parser = argparse.ArgumentParser(
        prog='biostructbenchmark',
        description='Compare experimental and predicted DNA-protein complex structures',
        formatter_class=argparse.RawDescriptionHelpFormatter,
        epilog="""
Examples:
  # Single file comparison with basic RMSD
  biostructbenchmark observed.pdb predicted.pdb
  
  # Multi-frame alignment analysis
  biostructbenchmark -e experimental.pdb -p predicted.pdb --multi-frame
  
  # Directory comparison with full analysis
  biostructbenchmark -e experimental/ -p predicted/ -o results/ --all-benchmarks
  
  # Specific analyses with visualization
  biostructbenchmark -e exp.pdb -p pred.pdb -o out/ --curves --bfactor --visualize
  
  # Multi-frame with detailed export
  biostructbenchmark -e exp.pdb -p pred.pdb --multi-frame --export-all
        """
    )
    
    # Version
    parser.add_argument(
        '-v', '--version',
        action='version',
        version=f'biostructbenchmark {get_version()}',
        help='Show version and exit'
    )
    
    # Input arguments
    input_group = parser.add_mutually_exclusive_group(required=True)
    
    # New style - explicit experimental/predicted
    input_group.add_argument(
        '-e', '--experimental',
        type=lambda x: validate_path(x, must_exist=True, allow_directory=True),
        help='Path to experimental structure file or directory'
    )
    
    # Legacy positional arguments
    input_group.add_argument(
        'legacy_files',
        nargs='*',
        help='Legacy format: observed_file predicted_file'
    )
    
    # Predicted structures
    parser.add_argument(
        '-p', '--predicted',
        type=lambda x: validate_path(x, must_exist=True, allow_directory=True),
        help='Path to predicted structure file or directory (required with -e)'
    )
    
    # Output directory
    parser.add_argument(
        '-o', '--output',
        type=lambda x: validate_path(x, must_exist=False, allow_directory=True),
        default=Path('./biostructbenchmark_results'),
        help='Output directory for results (default: ./biostructbenchmark_results)'
    )
    
    # Analysis options
    analysis_group = parser.add_argument_group('Analysis Options')
    
    analysis_group.add_argument(
        '--all-benchmarks',
        action='store_true',
        help='Run all analyses including multi-frame alignment'
    )
    
    analysis_group.add_argument(
        '--multi-frame',
        action='store_true',
        help='Perform multi-frame alignment analysis (3 reference frames)'
    )
    
    analysis_group.add_argument(
        '--rmsd-only',
        action='store_true', 
        help='Perform only basic RMSD analysis (fastest)'
    )
    
    analysis_group.add_argument(
        '--curves',
        action='store_true',
        help='Perform CURVES+ DNA geometry analysis'
    )
    
    analysis_group.add_argument(
        '--bfactor',
        action='store_true',
        help='Analyze B-factors vs confidence metrics'
    )
    
    analysis_group.add_argument(
        '--consensus',
        action='store_true', 
        help='Generate consensus error mapping (requires multiple structure pairs)'
    )
    
    analysis_group.add_argument(
        '--mutations',
        action='store_true',
        help='Detect and analyze mutations between structures'
    )
    
    analysis_group.add_argument(
        '--hbond',
        action='store_true',
        help='Analyze hydrogen bond networks between structures'
    )
    
    analysis_group.add_argument(
        '--dssr',
        action='store_true',
        help='Analyze DNA structural parameters using X3DNA-DSSR (focuses on 5 critical protein-DNA binding parameters)'
    )
    
    analysis_group.add_argument(
        '--visualize',
        action='store_true',
        help='Generate publication-quality plots and visualizations'
    )
    
    # Processing options
    processing_group = parser.add_argument_group('Processing Options')
    
    processing_group.add_argument(
        '--parallel',
        type=int,
        metavar='N',
        help='Number of parallel processes for batch analysis (default: auto-detect)'
    )
    
    processing_group.add_argument(
        '--verbose',
        action='store_true',
        help='Enable verbose output'
    )
    
    processing_group.add_argument(
        '--quiet',
        action='store_true',
        help='Suppress non-essential output'
    )
    
    # Advanced options
    advanced_group = parser.add_argument_group('Advanced Options')
    
    advanced_group.add_argument(
        '--rmsd-threshold',
        type=float,
        default=3.0,
        help='RMSD threshold for consensus error analysis (default: 3.0 Å)'
    )
    
    advanced_group.add_argument(
        '--reference-frame',
        choices=['full', 'protein', 'dna', 'multi'],
        default='full',
        help='Reference frame for alignment (default: full, use "multi" for all three frames)'
    )
    
    advanced_group.add_argument(
        '--output-format',
        choices=['csv', 'json', 'both'],
        default='csv',
        help='Output format for data files (default: csv)'
    )
    
    advanced_group.add_argument(
        '--export-all',
        action='store_true',
        help='Export all intermediate files and detailed analyses'
    )
    
    advanced_group.add_argument(
        '--save-aligned',
        action='store_true',
        help='Save aligned structure PDB files'
    )
    
    return parser


def validate_arguments(args: argparse.Namespace) -> argparse.Namespace:
    """Validate and post-process parsed arguments"""
    
    # Handle legacy format
    if args.legacy_files:
        if len(args.legacy_files) != 2:
            print("Error: Legacy format requires exactly 2 files (observed predicted)", file=sys.stderr)
            sys.exit(1)
        
        args.experimental = validate_path(args.legacy_files[0], must_exist=True)
        args.predicted = validate_path(args.legacy_files[1], must_exist=True)
        
        # Set default for legacy mode
        if not any([args.all_benchmarks, args.multi_frame, args.rmsd_only, args.curves, 
                   args.bfactor, args.consensus, args.mutations, args.visualize]):
            args.rmsd_only = True
    
    # Validate experimental/predicted pair
    if args.experimental and not args.predicted:
        print("Error: --predicted/-p is required when using --experimental/-e", file=sys.stderr)
        sys.exit(1)
    
    # Handle multi-frame and reference-frame interaction
    if args.multi_frame or args.reference_frame == 'multi':
        args.multi_frame = True
        args.reference_frame = 'multi'
    
    # All benchmarks includes multi-frame
    if args.all_benchmarks:
        args.multi_frame = True
    
    # Set default analysis if none specified
    if not any([args.all_benchmarks, args.multi_frame, args.rmsd_only, args.curves, 
               args.bfactor, args.consensus, args.mutations, args.visualize]):
        args.rmsd_only = True
    
    # Handle conflicting options
    if args.verbose and args.quiet:
        print("Error: --verbose and --quiet are mutually exclusive", file=sys.stderr)
        sys.exit(1)
    
    # Create output directory
    args.output.mkdir(parents=True, exist_ok=True)
    
    # --parallel is accepted for backward compatibility, but batch
    # processing is sequential: nothing reads this value. Warn honestly
    # when the user explicitly asked for parallelism instead of silently
    # ignoring the request (review finding F16).
    if args.parallel is None:
        args.parallel = min(4, os.cpu_count() or 1)
    else:
        print(f"Warning: --parallel is accepted but batch processing is "
              f"sequential; the requested value ({args.parallel}) is ignored",
              file=sys.stderr)
    
    # Set export flags based on options
    if args.export_all:
        args.save_aligned = True
        args.output_format = 'both'
    
    return args


def arg_parser() -> argparse.Namespace:
    """Main argument parsing function with validation"""
    parser = create_argument_parser()
    args = parser.parse_args()
    return validate_arguments(args)


def get_analysis_flags(args: argparse.Namespace) -> Dict[str, bool]:
    """Extract analysis flags as dictionary"""
    return {
        'rmsd': True,  # Always perform basic RMSD
        'multi_frame': args.multi_frame or args.all_benchmarks,
        'rmsd_only': args.rmsd_only,
        'curves': args.curves or args.all_benchmarks,
        'bfactor': args.bfactor or args.all_benchmarks,
        'consensus': args.consensus or args.all_benchmarks,
        'mutations': args.mutations or args.all_benchmarks,
        'hbond': args.hbond or args.all_benchmarks,
        'dssr': args.dssr or args.all_benchmarks,
        'visualize': args.visualize or args.all_benchmarks,
        'all_benchmarks': args.all_benchmarks
    }


def get_structure_pairs(args: argparse.Namespace) -> List[Tuple[Path, Path]]:
    """Get list of (experimental, predicted) structure file pairs"""
    pairs = []
    
    if args.experimental.is_file() and args.predicted.is_file():
        # Single file pair
        pairs.append((args.experimental, args.predicted))
    elif args.experimental.is_dir() and args.predicted.is_dir():
        # Directory matching
        exp_files = find_structure_files(args.experimental)
        pred_files = find_structure_files(args.predicted)
        
        # First try exact stem matching
        exp_stems = {f.stem: f for f in exp_files}
        pred_stems = {f.stem: f for f in pred_files}
        common_stems = set(exp_stems.keys()) & set(pred_stems.keys())
        pairs = [(exp_stems[stem], pred_stems[stem]) for stem in sorted(common_stems)]
        
        # If no exact matches, try intelligent matching based on structure IDs
        if not pairs:
            pairs = _match_structure_pairs_by_id(exp_files, pred_files)
        
        if not pairs:
            print(f"Warning: No matching structure pairs found between directories")
            print(f"Experimental files ({len(exp_files)}): {[f.name for f in exp_files[:3]]}{'...' if len(exp_files) > 3 else ''}")
            print(f"Predicted files ({len(pred_files)}): {[f.name for f in pred_files[:3]]}{'...' if len(pred_files) > 3 else ''}")
    else:
        print("Error: Both experimental and predicted must be files or both must be directories", file=sys.stderr)
        sys.exit(1)
    
    return pairs


def _match_structure_pairs_by_id(exp_files: List[Path], pred_files: List[Path]) -> List[Tuple[Path, Path]]:
    """
    Intelligent structure pairing based on extracted structure IDs
    
    Handles cases like:
    - p456_02_experimental.pdb <-> p456_02_alphafold3.cif
    - p456_16_experimental.pdb <-> p456_16_alphafold.cif
    """
    import re
    
    def extract_structure_id(filename: str) -> Optional[str]:
        """Extract structure ID from filename (e.g., 'p456_02' from 'p456_02_experimental.pdb')"""
        # Pattern to match common ID formats: p456_02, 1abc, 2xyz_A, etc.
        patterns = [
            r'(p\d+_\d+)',  # p456_02 format
            r'(\d[a-zA-Z0-9]{3})',  # PDB ID format (1abc)
            r'([a-zA-Z]+\d+)',  # General alphanumeric
        ]
        
        for pattern in patterns:
            match = re.search(pattern, filename.lower())
            if match:
                return match.group(1)
        return None
    
    # Build ID mappings
    exp_by_id = {}
    pred_by_id = {}
    
    for exp_file in exp_files:
        struct_id = extract_structure_id(exp_file.stem)
        if struct_id:
            exp_by_id[struct_id] = exp_file
    
    for pred_file in pred_files:
        struct_id = extract_structure_id(pred_file.stem)
        if struct_id:
            pred_by_id[struct_id] = pred_file
    
    # Find matching pairs
    pairs = []
    matched_ids = set(exp_by_id.keys()) & set(pred_by_id.keys())
    
    for struct_id in sorted(matched_ids):
        pairs.append((exp_by_id[struct_id], pred_by_id[struct_id]))
    
    if pairs:
        print(f"Found {len(pairs)} structure pairs using ID matching:")
        for exp_file, pred_file in pairs[:3]:
            print(f"  {exp_file.name} <-> {pred_file.name}")
        if len(pairs) > 3:
            print(f"  ... and {len(pairs) - 3} more pairs")
    
    return pairs


def export_multi_frame_results(result, output_dir: Path, format: str = 'both'):
    """Export multi-frame alignment results to CSV and/or JSON"""
    from biostructbenchmark.core.alignment import export_residue_rmsd_csv
    
    if format in ['csv', 'both']:
        # Export CSV for each frame
        export_residue_rmsd_csv(
            result.full_structure.residue_rmsds,
            output_dir / "rmsd_full_structure.csv",
            "full_to_experimental"
        )
        
        export_residue_rmsd_csv(
            result.dna_to_protein.residue_rmsds,
            output_dir / "rmsd_dna_to_protein.csv",
            "dna_to_protein_reference"
        )
        
        export_residue_rmsd_csv(
            result.dna_to_dna.residue_rmsds,
            output_dir / "rmsd_dna_standalone.csv",
            "dna_to_dna"
        )
    
    if format in ['json', 'both']:
        from datetime import datetime
        import json
        import numpy as np
        
        def convert_numpy_types(obj):
            """Convert numpy types to Python native types for JSON serialization"""
            if isinstance(obj, np.integer):
                return int(obj)
            elif isinstance(obj, np.floating):
                return float(obj)
            elif isinstance(obj, np.ndarray):
                return obj.tolist()
            elif isinstance(obj, dict):
                return {key: convert_numpy_types(value) for key, value in obj.items()}
            elif isinstance(obj, list):
                return [convert_numpy_types(item) for item in obj]
            else:
                return obj
        
        # Create comprehensive JSON summary with proper type conversion
        summary = {
            'metadata': {
                'timestamp': datetime.now().isoformat(),
                'version': get_version(),
                'analysis_type': 'multi_frame_dna_protein_complex'
            },
            'summary': convert_numpy_types(result.get_summary()),
            'detailed_analysis': {
                'global_alignment': {
                    'description': 'Combined protein + DNA structural alignment',
                    'overall_rmsd_angstrom': float(result.full_structure.overall_rmsd),
                    'aligned_atom_count': int(result.full_structure.aligned_atom_count),
                    'structural_unit_count': len(result.full_structure.residue_rmsds),
                    'protein_residues': len([r for r in result.full_structure.residue_rmsds 
                                            if r.molecule_type == 'protein']),
                    'dna_nucleotides': len([r for r in result.full_structure.residue_rmsds 
                                          if r.molecule_type == 'dna']),
                    'highest_error_units': [
                        {
                            'unit_id': r.residue_id, 
                            'rmsd_angstrom': float(r.rmsd),
                            'unit_type': r.residue_type,
                            'molecule_type': r.molecule_type
                        }
                        for r in sorted(result.full_structure.residue_rmsds, 
                                      key=lambda x: x.rmsd, reverse=True)[:5]
                    ]
                },
                'dna_positioning': {
                    'description': 'DNA positioned relative to protein reference',
                    'overall_rmsd_angstrom': float(result.dna_to_protein.overall_rmsd),
                    'aligned_atom_count': int(result.dna_to_protein.aligned_atom_count),
                    'accuracy_assessment': interpret_dna_positioning(result.dna_to_protein.overall_rmsd)
                },
                'dna_structure': {
                    'description': 'Standalone DNA structural accuracy',
                    'overall_rmsd_angstrom': float(result.dna_to_dna.overall_rmsd),
                    'aligned_atom_count': int(result.dna_to_dna.aligned_atom_count),
                    'accuracy_assessment': interpret_dna_accuracy(result.dna_to_dna.overall_rmsd)
                },
                'comparative_analysis': convert_numpy_types(generate_comparative_analysis(result))
            }
        }
        
        # Export JSON with comprehensive error handling
        try:
            with open(output_dir / "multi_frame_analysis.json", 'w') as f:
                json.dump(summary, f, indent=2, ensure_ascii=False)
        except TypeError as e:
            print(f"Warning: JSON serialization issue, applying additional type conversion: {e}")
            summary = convert_numpy_types(summary)
            with open(output_dir / "multi_frame_analysis.json", 'w') as f:
                json.dump(summary, f, indent=2, ensure_ascii=False)


# Named RMSD quality scales. These are the only two the tool uses; the
# README documents them from here, and a third unlabeled scale reading
# 'excellent' at its own boundary (the pre-2026-12-11 state: README said
# 2.0/3.5/5.0 while these two said 3/5/8 and 2/3/4.5) is the defect that
# made the published bands disagree. Each is a different measure with a
# different tolerance, which is why there are two, not one.
RMSD_SCALE_POSITIONING = (3.0, 5.0, 8.0)
"""Interface positioning (superposed DNA vs protein frame): excellent < 3 Å
(Accurate DNA-protein interface prediction), good < 5 Å (minor errors),
moderate < 8 Å, poor at or beyond."""
RMSD_SCALE_ACCURACY = (2.0, 3.0, 4.5)
"""Standalone DNA geometry (superposed DNA RMSD): excellent < 2 Å
(near-crystallographic), good < 3 Å, moderate < 4.5 Å, poor at or beyond."""


def interpret_dna_positioning(rmsd: float) -> str:
    """Interpret DNA positioning RMSD on RMSD_SCALE_POSITIONING"""
    good, moderate, _ = RMSD_SCALE_POSITIONING
    if rmsd < good:
        return "Excellent - Accurate DNA-protein interface prediction"
    elif rmsd < moderate:
        return "Good - Minor interface positioning errors"
    elif rmsd < _:
        return "Moderate - Significant interface errors"
    else:
        return "Poor - DNA positioning is unreliable"


def interpret_dna_accuracy(rmsd: float) -> str:
    """Interpret standalone DNA RMSD on RMSD_SCALE_ACCURACY"""
    good, moderate, _ = RMSD_SCALE_ACCURACY
    if rmsd < good:
        return "Excellent - Near-crystallographic accuracy"
    elif rmsd < moderate:
        return "Good - Minor geometric distortions"
    elif rmsd < _:
        return "Moderate - Noticeable structural deviations"
    else:
        return "Poor - Major geometric errors"


def generate_comparative_analysis(result) -> str:
    """Generate comparative analysis text"""
    positioning_error = result.dna_to_protein.overall_rmsd
    structural_error = result.dna_to_dna.overall_rmsd
    
    if positioning_error > structural_error * 1.5:
        return "DNA structure is accurate but positioning relative to protein is poor - interface prediction issues"
    elif structural_error > positioning_error * 1.5:
        return "DNA positioning is reasonable but internal structure is distorted - geometry prediction issues"
    else:
        return "DNA structural and positioning errors are comparable - uniform prediction quality"


def print_multi_frame_summary(result):
    """Print formatted summary of multi-frame alignment results"""
    print("\n" + "=" * 70)
    print("MULTI-FRAME ALIGNMENT ANALYSIS RESULTS")
    print("=" * 70)
    
    print(f"\n1. FULL STRUCTURE ALIGNMENT")
    print(f"   Overall RMSD: {result.full_structure.overall_rmsd:.2f} Å")
    print(f"   Aligned atoms: {result.full_structure.aligned_atom_count}")
    print(f"   Residues analyzed: {len(result.full_structure.residue_rmsds)}")
    
    print(f"\n2. DNA POSITIONING (relative to protein)")
    print(f"   DNA RMSD: {result.dna_to_protein.overall_rmsd:.2f} Å")
    print(f"   Assessment: {interpret_dna_positioning(result.dna_to_protein.overall_rmsd)}")
    
    print(f"\n3. DNA STRUCTURE (standalone)")
    print(f"   DNA RMSD: {result.dna_to_dna.overall_rmsd:.2f} Å")
    print(f"   Assessment: {interpret_dna_accuracy(result.dna_to_dna.overall_rmsd)}")
    
    print(f"\n4. COMPARATIVE ANALYSIS")
    print(f"   {generate_comparative_analysis(result)}")
    
    print("\n" + "=" * 70)


# Main execution function
def main():
    """Legacy CLI entry point — delegates to the maintained console script.

    The console-script target is biostructbenchmark.__main__:main (see
    pyproject.toml [project.scripts]). This function used to carry a
    divergent, broken copy of the orchestration: it imported a nonexistent
    ``perform_multi_frame_alignment`` from core.alignment, and passed file
    paths straight to ``compare_structures`` (which requires loaded
    Bio.PDB.Structure objects), so both of its main analysis paths failed
    while the real entry point worked. One implementation, one behavior
    (review findings F16/F17 family).
    """
    from biostructbenchmark.__main__ import main as _console_main
    return _console_main()


if __name__ == "__main__":
    sys.exit(main())