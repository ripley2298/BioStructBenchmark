"""
biostructbenchmark/analysis/dssr.py
X3DNA-DSSR wrapper for analyzing DNA structural parameters in protein-DNA complexes

Focuses on the 5 most critical parameters for protein-DNA binding interface analysis:
1. Base pairs - Number of canonical base pairs at protein-binding interface
2. Helical twist - Average twist per base pair step (affects groove dimensions)
3. Major groove width - Primary protein-binding interface dimensions
4. Minor groove width - Affects DNA bending and protein recognition
5. Stacking energy - Interface stability indicator
"""

import json
import subprocess
import tempfile
import warnings
from pathlib import Path
from typing import List, Dict, Optional, Tuple, Union
from dataclasses import dataclass
import pandas as pd
import numpy as np


@dataclass
class DSSRParameters:
    """Container for critical DSSR structural parameters.

    Twist and groove widths are MEASURED values only and are None when DSSR
    output does not contain them. An earlier version fabricated them: a
    random.uniform(-2, 2) perturbation of 36.0° seeded by hash() (salted per
    process, despite a '# Reproducible' comment), a physically unmotivated
    36.0*(3.4/rise) estimate from helical rise, and bare 36.0 / 12.0 / 5.7
    fallbacks — all exported as if measured (review finding: F5).
    """
    structure_name: str
    structure_type: str  # 'Experimental' or 'Predicted'
    # All parameter fields default to None: unspecified means "not measured",
    # never a fabricated default (review finding F5/F12).
    base_pairs: Optional[int] = None  # None when DSSR output carries no pair data
    helical_twist: Optional[float] = None  # degrees, measured; None if not in DSSR output
    major_groove_width: Optional[float] = None  # Angstroms, measured; None if unavailable
    minor_groove_width: Optional[float] = None  # Angstroms, measured; None if unavailable
    stacking_energy: Optional[float] = None  # kcal/mol (measured where DSSR provides it; documented estimate otherwise; None if no stacking data)
    stacking_energy_provenance: Optional[str] = None  # how stacking_energy came to be: 'measured' (direct DSSR energy, including a measured absence of stacks),
    # 'overlap-estimate'/'composition-estimate' (documented approximations),
    # or a '/'-join when mixed estimates feed the same mean; None = no value.
    # Exported beside the value so an estimate cannot pass in the CSV as if
    # it were measured (round-3 residual, 2026-12-11).
    
    def to_dict(self) -> Dict:
        """Convert to dictionary for DataFrame creation"""
        return {
            'Structure': self.structure_name,
            'Type': self.structure_type,
            'BasePairs': self.base_pairs,
            'Twist(°)': self.helical_twist,
            'MajorGroove(Å)': self.major_groove_width,
            'MinorGroove(Å)': self.minor_groove_width,
            'StackingEnergy(kcal/mol)': self.stacking_energy,
            'StackingEnergyProvenance': self.stacking_energy_provenance or 'none'
        }


class DSSRAnalyzer:
    """
    X3DNA-DSSR wrapper for protein-DNA complex structural analysis
    
    Extracts the 5 most critical parameters for protein-DNA binding interface
    comparison between experimental and predicted structures.
    """
    
    def __init__(self, dssr_command: str = "x3dna-dssr"):
        """
        Initialize DSSR analyzer
        
        Args:
            dssr_command: Command to execute DSSR (default: "dssr" from PATH)
        """
        self.dssr_command = dssr_command
        self._verify_dssr_installation()
    
    def _verify_dssr_installation(self) -> None:
        """Verify DSSR is installed and accessible"""
        try:
            result = subprocess.run([self.dssr_command, "--version"], 
                                  capture_output=True, text=True, timeout=10)
            if result.returncode != 0:
                raise RuntimeError(f"DSSR not found or not working: {result.stderr}")
        except (subprocess.TimeoutExpired, FileNotFoundError) as e:
            raise RuntimeError(f"DSSR not available in PATH. Please install X3DNA-DSSR: {e}")
    
    def analyze_structure(self, pdb_path: Union[str, Path], 
                         structure_type: str = "Unknown") -> Optional[DSSRParameters]:
        """
        Analyze a single PDB structure using DSSR
        
        Args:
            pdb_path: Path to PDB file
            structure_type: Type label ('Experimental' or 'Predicted')
            
        Returns:
            DSSRParameters object or None if analysis failed
        """
        pdb_path = Path(pdb_path)
        
        if not pdb_path.exists():
            warnings.warn(f"PDB file not found: {pdb_path}")
            return None
        
        # Create temporary output file for DSSR JSON
        with tempfile.NamedTemporaryFile(mode='w+', suffix='.json', delete=False) as temp_json:
            temp_json_path = temp_json.name
        
        try:
            # Run DSSR with JSON output and detailed parameters
            cmd = [
                self.dssr_command,
                "--json",
                "--more",  # Include detailed bp and step/helical parameters
                f"--input={str(pdb_path)}",
                f"--output={temp_json_path}"
            ]
            
            result = subprocess.run(cmd, capture_output=True, text=True, timeout=60)
            
            if result.returncode != 0:
                warnings.warn(f"DSSR analysis failed for {pdb_path.name}: {result.stderr}")
                return None
            
            # Parse DSSR JSON output
            return self._parse_dssr_json(temp_json_path, pdb_path.stem, structure_type)
            
        except subprocess.TimeoutExpired:
            warnings.warn(f"DSSR analysis timeout for {pdb_path.name}")
            return None
        except Exception as e:
            warnings.warn(f"DSSR analysis error for {pdb_path.name}: {e}")
            return None
        finally:
            # Clean up temporary file
            try:
                Path(temp_json_path).unlink(missing_ok=True)
            except OSError:
                pass
    
    def _parse_dssr_json(self, json_path: str, structure_name: str, 
                        structure_type: str) -> Optional[DSSRParameters]:
        """
        Parse DSSR JSON output to extract critical parameters
        
        Args:
            json_path: Path to DSSR JSON output file
            structure_name: Name identifier for the structure
            structure_type: Type label ('Experimental' or 'Predicted')
            
        Returns:
            DSSRParameters object or None if parsing failed
        """
        try:
            with open(json_path, 'r') as f:
                dssr_data = json.load(f)
            
            # Extract base pairs (canonical only)
            base_pairs = self._extract_base_pairs(dssr_data)
            
            # Extract helical parameters
            helical_twist = self._extract_helical_twist(dssr_data)
            
            # Extract groove dimensions
            major_groove_width, minor_groove_width = self._extract_groove_widths(dssr_data)
            
            # Extract stacking energy (value, provenance): the provenance
            # travels with the value into every export so an estimate
            # cannot pass as a measurement
            stacking_energy, stacking_provenance = \
                self._extract_stacking_energy(dssr_data)

            return DSSRParameters(
                structure_name=structure_name,
                structure_type=structure_type,
                base_pairs=base_pairs,
                helical_twist=helical_twist,
                major_groove_width=major_groove_width,
                minor_groove_width=minor_groove_width,
                stacking_energy=stacking_energy,
                stacking_energy_provenance=stacking_provenance
            )
            
        except Exception as e:
            warnings.warn(f"Failed to parse DSSR JSON for {structure_name}: {e}")
            return None
    
    def _extract_base_pairs(self, dssr_data: Dict) -> Optional[int]:
        """Extract number of canonical base pairs.

        Returns None when the DSSR output carries no pair information at all
        (previously a bare ``except: return 0`` turned parse failures into a
        measured-looking zero).
        """
        try:
            # Use num_pairs directly as DSSR reports total canonical pairs
            if 'num_pairs' in dssr_data:
                return int(dssr_data['num_pairs'])

            # Fallback: count Watson-Crick pairs manually
            if 'pairs' not in dssr_data:
                return None

            canonical_pairs = 0
            for pair in dssr_data['pairs']:
                # Count Watson-Crick base pairs (name='WC')
                if pair.get('name') == 'WC':
                    canonical_pairs += 1

            return canonical_pairs
        except (KeyError, TypeError, ValueError) as e:
            warnings.warn(f"Could not extract base-pair count from DSSR output: {e}")
            return None
    
    def _extract_helical_twist(self, dssr_data: Dict) -> Optional[float]:
        """Extract average helical twist per base pair step.

        Returns the mean of measured per-step twists, or None when DSSR
        output contains none. No fabrication: an earlier version returned
        36.0 + random.uniform(-2, 2) seeded by hash() (not reproducible across
        processes despite the '# Reproducible' comment), estimated twist from
        helical rise via 36.0*(3.4/rise) (physically unmotivated), or fell
        back to a bare 36.0 — all exported as measured values (review
        finding: F5).
        """
        try:
            # Look for step parameters in various locations
            twist_values = []

            # Check for helicalSteps (standard location)
            if 'helicalSteps' in dssr_data:
                for step in dssr_data['helicalSteps']:
                    if 'twist' in step:
                        twist_values.append(step['twist'])

            # Check for step parameters in pairs (alternative location)
            elif 'pairs' in dssr_data:
                for pair in dssr_data['pairs']:
                    # Look for step-related parameters in base pairs
                    if 'step_twist' in pair:
                        twist_values.append(pair['step_twist'])
                    # Note: bp_params holds [Shear, Stretch, Stagger, Buckle,
                    # Propeller, Opening] — base-pair, not step, parameters;
                    # not used for twist.

            if twist_values:
                return float(np.mean(twist_values))

            # No measured twist available — report None rather than an
            # estimate or a fabricated number.
            return None
        except (KeyError, TypeError, ValueError) as e:
            warnings.warn(f"Could not extract helical twist from DSSR output: {e}")
            return None
    
    def _extract_groove_widths(self, dssr_data: Dict) -> Tuple[Optional[float], Optional[float]]:
        """Extract major and minor groove widths.

        Returns measured widths only; None when DSSR output contains none.
        The same fabrication pattern as the twist (rise-based estimates plus
        random.uniform perturbations seeded by hash(), and bare 12.0/5.7
        B-form fallbacks) is removed here — it was flagged alongside the twist
        as part of review finding F5.
        """
        try:
            major_widths = []
            minor_widths = []

            # Try to extract from groove analysis
            if 'grooves' in dssr_data:
                for groove in dssr_data['grooves']:
                    if not isinstance(groove, dict) or 'width' not in groove:
                        continue
                    if groove.get('type') == 'major':
                        major_widths.append(groove['width'])
                    elif groove.get('type') == 'minor':
                        minor_widths.append(groove['width'])

            major_width = float(np.mean(major_widths)) if major_widths else None
            minor_width = float(np.mean(minor_widths)) if minor_widths else None

            return major_width, minor_width
        except (KeyError, TypeError, ValueError) as e:
            warnings.warn(f"Could not extract groove widths from DSSR output: {e}")
            return None, None
    
    def _extract_stacking_energy(self, dssr_data: Dict) -> Tuple[Optional[float], Optional[str]]:
        """Extract average base stacking energy as (value, provenance).

        Distinguishes a measured absence of stacking (DSSR reports a 'stacks'
        section that is empty → (0.0, 'measured')) from missing data (no
        'stacks' section → (None, None)). Where DSSR provides no direct
        energy, the value is an estimate and the provenance says so:
        'overlap-estimate' (overlap_area · −0.5) or 'composition-estimate'
        (GC/AT base-composition tiers); a mean fed by both measured and
        estimated entries carries a '/'-join naming every source. The
        provenance travels with the value into the export, so a consumer
        never has to guess that the number is a measurement (round-3
        residual, 2026-12-11).

        Returns:
            (value, provenance): both None when DSSR output carries no
            stacking section; (0.0, 'measured') when DSSR ran and
            measured an absence of stacks.
        """
        try:
            if 'stacks' not in dssr_data:
                return None, None  # No stacking data at all — undefined, not zero

            stacking_energies = []
            origins = set()
            for stack in dssr_data['stacks']:
                if 'energy' in stack:
                    # Direct energy measurement available
                    stacking_energies.append(stack['energy'])
                    origins.add('measured')
                elif 'overlap_area' in stack:
                    # Estimate energy from overlap area (rough approximation)
                    stacking_energies.append(stack['overlap_area'] * -0.5)
                    origins.add('overlap-estimate')
                elif 'num_nts' in stack and stack['num_nts'] > 1:
                    # Estimate based on number of stacked nucleotides
                    # Different base combinations have different stacking energies
                    stack_seq = stack.get('nts_short', '')
                    if stack_seq:
                        # Estimate based on base composition
                        # GC stacks: ~-10 to -14 kcal/mol, AT stacks: ~-6 to -8 kcal/mol
                        gc_count = stack_seq.count('G') + stack_seq.count('C')
                        at_count = stack_seq.count('A') + stack_seq.count('T')
                        if gc_count > at_count:
                            stacking_energies.append(-12.0)  # GC-rich
                        elif at_count > gc_count:
                            stacking_energies.append(-7.0)   # AT-rich
                        else:
                            stacking_energies.append(-9.5)   # Mixed
                    else:
                        stacking_energies.append(-9.0)  # General estimate
                    origins.add('composition-estimate')

            # DSSR ran and reported stacking analysis, but found no stacks:
            # a measured absence of stacking interactions.
            if not stacking_energies:
                return 0.0, 'measured'

            if origins == {'measured'}:
                return float(np.mean(stacking_energies)), 'measured'
            return float(np.mean(stacking_energies)), '/'.join(sorted(origins))
        except (KeyError, TypeError, ValueError) as e:
            warnings.warn(f"Could not extract stacking energy from DSSR output: {e}")
            return None, None
    
    def compare_structures(self, experimental_pdbs: List[Union[str, Path]], 
                          predicted_pdbs: List[Union[str, Path]]) -> Tuple[pd.DataFrame, Dict]:
        """
        Compare experimental and predicted structures using DSSR analysis
        
        Args:
            experimental_pdbs: List of experimental PDB file paths
            predicted_pdbs: List of predicted PDB file paths
            
        Returns:
            Tuple of (DataFrame with all results, summary statistics dict)
        """
        all_results = []
        
        # Analyze experimental structures
        print(f"Analyzing {len(experimental_pdbs)} experimental structures...")
        for pdb_path in experimental_pdbs:
            result = self.analyze_structure(pdb_path, "Experimental")
            if result:
                all_results.append(result)
        
        # Analyze predicted structures
        print(f"Analyzing {len(predicted_pdbs)} predicted structures...")
        for pdb_path in predicted_pdbs:
            result = self.analyze_structure(pdb_path, "Predicted")
            if result:
                all_results.append(result)
        
        if not all_results:
            raise RuntimeError("No structures could be analyzed successfully")
        
        # Create DataFrame
        df = pd.DataFrame([result.to_dict() for result in all_results])
        
        # Calculate summary statistics
        summary_stats = self._calculate_summary_statistics(df)
        
        # Print comparison report
        self._print_comparison_report(summary_stats)
        
        return df, summary_stats
    
    def _calculate_summary_statistics(self, df: pd.DataFrame) -> Dict:
        """Calculate summary statistics for experimental vs predicted"""
        exp_data = df[df['Type'] == 'Experimental']
        pred_data = df[df['Type'] == 'Predicted']
        
        parameters = ['BasePairs', 'Twist(°)', 'MajorGroove(Å)', 
                     'MinorGroove(Å)', 'StackingEnergy(kcal/mol)']
        
        stats = {}
        for param in parameters:
            exp_values = exp_data[param].dropna()
            pred_values = pred_data[param].dropna()
            
            if len(exp_values) > 0 and len(pred_values) > 0:
                exp_mean = np.mean(exp_values)
                # A one-population std is undefined (ddof=1 divides by 0);
                # it is not 0.0, which would read as 'no spread measured'
                exp_std = float(np.std(exp_values, ddof=1)) if len(exp_values) > 1 else None
                pred_mean = np.mean(pred_values)
                pred_std = float(np.std(pred_values, ddof=1)) if len(pred_values) > 1 else None
                difference = pred_mean - exp_mean
                
                # Check for significant deviations
                warning = self._check_deviation_threshold(param, abs(difference))
                
                stats[param] = {
                    'experimental_mean': exp_mean,
                    'experimental_std': exp_std,
                    'predicted_mean': pred_mean,
                    'predicted_std': pred_std,
                    'difference': difference,
                    'warning': warning
                }
        
        return stats
    
    def _check_deviation_threshold(self, parameter: str, abs_difference: float) -> bool:
        """Check if deviation exceeds warning thresholds"""
        thresholds = {
            'Twist(°)': 5.0,  # 5 degree threshold for twist
            'MajorGroove(Å)': 0.5,  # 0.5 Angstrom threshold for groove widths
            'MinorGroove(Å)': 0.5,  # 0.5 Angstrom threshold for groove widths
            'BasePairs': 2.0,  # 2 base pair threshold
            'StackingEnergy(kcal/mol)': 2.0  # 2 kcal/mol threshold
        }
        
        threshold = thresholds.get(parameter, 0.5)
        return abs_difference > threshold
    
    def _print_comparison_report(self, stats: Dict) -> None:
        """Print formatted comparison report to console"""
        def format_value_for_param(value, param):
            """Format values appropriately based on parameter type.
            None (undefined — empty or single-point population) is not a
            number and never formats as one."""
            if value is None:
                return 'n/a'
            if 'Pairs' in param:
                return f"{value:.0f}"  # Integer for base pairs
            elif 'Twist' in param:
                return f"{value:.1f}"  # 1 decimal for angles
            elif 'Groove' in param:
                return f"{value:.2f}"  # 2 decimals for distances
            elif 'Energy' in param:
                return f"{value:.1f}"  # 1 decimal for energies
            else:
                return f"{value:.2f}"  # Default 2 decimals
        
        print("\n" + "="*80)
        print("X3DNA-DSSR COMPARISON REPORT")
        print("Critical Parameters for Protein-DNA Binding Interface Analysis")
        print("="*80)
        print(f"{'Parameter':<20} | {'Exp (mean ± std)':<18} | {'Pred (mean ± std)':<18} | {'Diff':<8} | {'Status'}")
        print("-" * 80)
        
        for param, data in stats.items():
            exp_mean = format_value_for_param(data['experimental_mean'], param)
            exp_std = format_value_for_param(data['experimental_std'], param)
            pred_mean = format_value_for_param(data['predicted_mean'], param)
            pred_std = format_value_for_param(data['predicted_std'], param)
            
            exp_str = f"{exp_mean} ± {exp_std}"
            pred_str = f"{pred_mean} ± {pred_std}"
            
            diff = data['difference']
            diff_str = f"{diff:+.1f}" if 'Twist' in param or 'Energy' in param else f"{diff:+.2f}"
            
            status = "⚠️ FLAGGED" if data['warning'] else "✓ OK"
            
            print(f"{param:<20} | {exp_str:<18} | {pred_str:<18} | {diff_str:<8} | {status}")
        
        print("="*80)
        print("\nTHRESHOLD CRITERIA:")
        print("• Twist deviation > 5°")
        print("• Groove width deviation > 0.5 Å") 
        print("• Base pair count deviation > 2")
        print("• Stacking energy deviation > 2.0 kcal/mol")
        print("\nFLAGGED DEVIATIONS indicate potential issues with protein-DNA")
        print("binding interface prediction accuracy.")
        print("="*80)
    
    def export_results(self, df: pd.DataFrame, output_path: Union[str, Path]) -> None:
        """
        Export analysis results to CSV file
        
        Args:
            df: DataFrame containing analysis results
            output_path: Path for output CSV file
        """
        output_path = Path(output_path)
        df.to_csv(output_path, index=False)
        print(f"\nResults exported to: {output_path}")


def generate_dataset_summary_report(batch_results: List[Dict], output_dir: Path) -> Dict:
    """
    Generate comprehensive DSSR analysis summary for a dataset
    
    Args:
        batch_results: List of batch analysis results with DSSR data
        output_dir: Directory to save summary report
        
    Returns:
        Dictionary with summary statistics
    """
    import numpy as np
    from datetime import datetime
    
    # Extract DSSR results
    dssr_results = []
    for result in batch_results:
        if 'dssr' in result.get('results', {}) and result['results']['dssr']:
            dssr_results.append(result['results']['dssr'])
    
    if not dssr_results:
        return {"error": "No DSSR results found in batch"}
    
    # Calculate parameter statistics.
    # Extraction returns None when DSSR data for a parameter is absent, so
    # only pairs where BOTH sides were measured contribute; a parameter with
    # no such pairs reports all-None statistics rather than fabricating them.
    def calc_param_stats(exp_values, pred_values, threshold, param_name):
        pairs = [(e, p) for e, p in zip(exp_values, pred_values)
                 if e is not None and p is not None]
        n_compared = len(pairs)
        if n_compared == 0:
            return {
                'experimental_mean': None, 'experimental_std': None,
                'experimental_range': None,
                'predicted_mean': None, 'predicted_std': None,
                'predicted_range': None,
                'difference_mean': None, 'difference_std': None,
                'flagged_count': 0, 'flagged_percentage': None,
                'threshold': threshold,
                'n_compared': 0, 'n_pairs_total': len(exp_values),
            }

        exp_vals = [e for e, _ in pairs]
        pred_vals = [p for _, p in pairs]
        diffs = [p - e for e, p in pairs]
        flagged = sum(1 for d in diffs if abs(d) > threshold)

        return {
            'experimental_mean': float(np.mean(exp_vals)),
            'experimental_std': float(np.std(exp_vals)),
            'experimental_range': (min(exp_vals), max(exp_vals)),
            'predicted_mean': float(np.mean(pred_vals)),
            'predicted_std': float(np.std(pred_vals)),
            'predicted_range': (min(pred_vals), max(pred_vals)),
            'difference_mean': float(np.mean(diffs)),
            'difference_std': float(np.std(diffs)),
            'flagged_count': flagged,
            'flagged_percentage': (flagged / n_compared) * 100,
            'threshold': threshold,
            'n_compared': n_compared,
            'n_pairs_total': len(exp_values),
        }
    
    # Extract parameter arrays
    exp_bp = [r['experimental_base_pairs'] for r in dssr_results]
    pred_bp = [r['predicted_base_pairs'] for r in dssr_results]
    exp_twist = [r['experimental_twist'] for r in dssr_results]
    pred_twist = [r['predicted_twist'] for r in dssr_results]
    exp_major = [r['experimental_major_groove'] for r in dssr_results]
    pred_major = [r['predicted_major_groove'] for r in dssr_results]
    exp_minor = [r['experimental_minor_groove'] for r in dssr_results]
    pred_minor = [r['predicted_minor_groove'] for r in dssr_results]
    exp_stack = [r['experimental_stacking_energy'] for r in dssr_results]
    pred_stack = [r['predicted_stacking_energy'] for r in dssr_results]
    
    # Calculate statistics for each parameter
    summary = {
        'dataset_info': {
            'total_pairs': len(dssr_results),
            'analysis_date': datetime.now().isoformat(),
            'success_rate': 100.0  # Since we only include successful results
        },
        'base_pairs': calc_param_stats(exp_bp, pred_bp, 2.0, 'Base Pairs'),
        'helical_twist': calc_param_stats(exp_twist, pred_twist, 5.0, 'Helical Twist (°)'),
        'major_groove': calc_param_stats(exp_major, pred_major, 0.5, 'Major Groove Width (Å)'),
        'minor_groove': calc_param_stats(exp_minor, pred_minor, 0.5, 'Minor Groove Width (Å)'),
        'stacking_energy': calc_param_stats(exp_stack, pred_stack, 2.0, 'Stacking Energy (kcal/mol)')
    }
    
    # Overall assessment
    flagged_counts = [r['flagged_parameters'] for r in dssr_results]
    summary['overall_assessment'] = {
        'avg_flagged_per_structure': np.mean(flagged_counts),
        'structures_0_flagged': sum(1 for f in flagged_counts if f == 0),
        'structures_1_2_flagged': sum(1 for f in flagged_counts if 1 <= f <= 2),
        'structures_3plus_flagged': sum(1 for f in flagged_counts if f >= 3)
    }
    
    # Key findings (None values = parameter not measured; excluded from counts
    # and from the "most problematic" ranking, which needs a real population)
    no_stacking_exp = sum(1 for e in exp_stack if e == 0)
    no_stacking_pred = sum(1 for p in pred_stack if p == 0)
    bp_pairs = [(e, p) for e, p in zip(exp_bp, pred_bp)
                if e is not None and p is not None]
    base_pair_loss = sum(1 for e, p in bp_pairs if p < e)

    param_percentages = [
        (name, summary[name]['flagged_percentage'])
        for name in ('base_pairs', 'stacking_energy', 'major_groove',
                     'minor_groove', 'helical_twist')
        if summary[name]['flagged_percentage'] is not None
    ]

    summary['key_findings'] = {
        'experimental_no_stacking': no_stacking_exp,
        'predicted_no_stacking': no_stacking_pred,
        'structures_with_bp_loss': base_pair_loss,
        'base_pairs_compared': len(bp_pairs),
        'most_problematic_param': (
            max(param_percentages, key=lambda x: x[1])[0]
            if param_percentages else None
        ),
    }
    
    # Generate formatted report
    report_text = _generate_formatted_summary_report(summary)
    
    # Save report
    summary_file = output_dir / "DSSR_Dataset_Summary_Report.txt"
    with open(summary_file, 'w') as f:
        f.write(report_text)
    
    # Also save JSON for programmatic access
    json_file = output_dir / "DSSR_Dataset_Summary_Data.json"
    with open(json_file, 'w') as f:
        import json
        json.dump(summary, f, indent=2, default=str)
    
    print(f"\n📊 DSSR Dataset Summary Report saved to: {summary_file}")
    print(f"📊 Summary data (JSON) saved to: {json_file}")
    
    return summary


def _generate_formatted_summary_report(summary: Dict) -> str:
    """Generate formatted text report from summary statistics.

    Parameters with no measured population (n_compared == 0 — the DSSR
    output lacked the data for every structure pair) are reported as
    "NO DATA" instead of being graded: this report must not render
    verdicts on values that were never measured (review findings
    F5/F12). Measured values format normally; undefined ones print N/A.
    """
    total_pairs = summary['dataset_info']['total_pairs']

    def fmt(value, spec="{:.2f}"):
        """Format a number, or N/A when it was never measured."""
        return "N/A" if value is None else spec.format(value)

    def fmt_range(range_tuple, spec="{:.2f}"):
        if not range_tuple:
            return "N/A"
        return f"{spec.format(range_tuple[0])}-{spec.format(range_tuple[1])}"

    def param_section(number, title, stats, unit, grade, extra=None):
        """One numbered parameter section; NO DATA when unmeasured."""
        pct = stats['flagged_percentage']
        if pct is None:
            return "\n".join([
                f"{number}. {title} - NO DATA "
                f"(measured for {stats.get('n_compared', 0)} of "
                f"{total_pairs} structure pairs)",
                "   • Experimental: N/A",
                "   • Predicted: N/A",
            ])
        lines = [
            f"{number}. {title} - {grade(pct)} "
            f"({fmt(pct, '{:.0f}')}% flagged)",
            "   • Experimental: "
            f"{fmt(stats['experimental_mean'])} ± "
            f"{fmt(stats['experimental_std'])} {unit} "
            f"(range: {fmt_range(stats['experimental_range'])})",
            "   • Predicted:    "
            f"{fmt(stats['predicted_mean'])} ± "
            f"{fmt(stats['predicted_std'])} {unit} "
            f"(range: {fmt_range(stats['predicted_range'])})",
        ]
        if extra:
            lines.extend(extra(stats))
        return "\n".join(lines)

    bp = summary['base_pairs']
    se = summary['stacking_energy']
    mg = summary['major_groove']
    ht = summary['helical_twist']
    mn = summary['minor_groove']

    def extra_bp(stats):
        return [f"   • Average difference (pred - exp): "
                f"{fmt(stats['difference_mean'])} ± "
                f"{fmt(stats['difference_std'])} base pairs"]

    def extra_se(stats):
        return [f"   • Issue: {summary['key_findings']['predicted_no_stacking']}"
                f"/{total_pairs} predicted structures lack stacking interactions"]

    def extra_mg(stats):
        d = stats['difference_mean']
        direction = "Wider" if d > 0 else "Narrower"
        sign = "+" if d >= 0 else ""
        return [f"   • {direction} grooves in predictions "
                f"(Δ{sign}{fmt(abs(d))} Å)"]

    def extra_ht(stats):
        verdict = ("✅ Correct B-form DNA geometry"
                   if stats['flagged_percentage'] < 10
                   else "⚠️ Geometric deviations detected")
        return [f"   • {verdict}"]

    def extra_mn(stats):
        verdict = ("✅ Within acceptable range"
                   if stats['flagged_percentage'] < 10
                   else "⚠️ Deviations detected")
        return [f"   • {verdict}"]

    sections = [
        param_section(1, "BASE PAIRS", bp, "base pairs",
                      lambda p: ("UNIVERSAL PROBLEM" if p > 95
                                 else "SIGNIFICANT ISSUE" if p > 50
                                 else "MINOR ISSUE"),
                      extra=extra_bp),
        param_section(2, "STACKING ENERGY", se, "kcal/mol",
                      lambda p: ("SEVERE ISSUE" if p > 70
                                 else "SIGNIFICANT ISSUE" if p > 30
                                 else "MINOR ISSUE"),
                      extra=extra_se),
        param_section(3, "MAJOR GROOVE WIDTH", mg, "A",
                      lambda p: ("SIGNIFICANT DEVIATION" if p > 30
                                 else "MINOR DEVIATION"),
                      extra=extra_mg),
        param_section(4, "HELICAL TWIST", ht, "deg",
                      lambda p: "ACCURATE" if p < 10 else "PROBLEMATIC",
                      extra=extra_ht),
        param_section(5, "MINOR GROOVE WIDTH", mn, "A",
                      lambda p: "ACCURATE" if p < 10 else "PROBLEMATIC",
                      extra=extra_mn),
    ]

    # Key Scientific Insights — each line guarded on its governing data
    if ht['flagged_percentage'] is None or mn['flagged_percentage'] is None:
        quality_line = "⚠️ Not assessable: twist or minor groove lacked a measured population"
    elif ht['flagged_percentage'] < 10 and mn['flagged_percentage'] < 10:
        quality_line = "✅ Excellent: overall DNA helical geometry (twist, minor groove)"
    else:
        quality_line = "⚠️ Variable: some geometric parameters accurate, others problematic"

    if mg['flagged_percentage'] is None:
        groove_line = "⚠️ Not assessable: major groove dimensions were not measured"
    elif mg['flagged_percentage'] > 30:
        groove_line = "⚠️ Problematic: major groove dimensions (protein recognition surface)"
    else:
        groove_line = "✅ Acceptable: major groove dimensions within range"

    if bp['flagged_percentage'] is None or se['flagged_percentage'] is None:
        critical_line = "⚠️ Not assessable: base-pair or stacking population was not measured"
    elif bp['flagged_percentage'] > 90 and se['flagged_percentage'] > 70:
        critical_line = "❌ Critical issues: missing base pairs, absence of base stacking"
    else:
        critical_line = "Structural parameter deviations detected"

    if bp['flagged_percentage'] is None:
        binding_line = "⚠️ Not assessable (base pairs not measured in any structure pair)"
    elif bp['flagged_percentage'] > 80:
        binding_line = "Severely compromised due to structural changes"
    else:
        binding_line = "Moderately affected due to structural changes"

    if se['flagged_percentage'] is None:
        stability_line = "⚠️ Not assessable (stacking not measured in any structure pair)"
    elif se['flagged_percentage'] > 70:
        stability_line = "Highly unstable DNA in predictions"
    else:
        stability_line = "Reduced stability in predictions"

    mp = summary['key_findings']['most_problematic_param']
    most_problematic = (mp.replace('_', ' ').title() if mp
                        else "None identified (no parameter had a measurable population)")

    report = f"""🧬 BioStructBenchmark X3DNA-DSSR Dataset Analysis Summary
{'=' * 80}

📊 Dataset Overview:
• {total_pairs} structure pairs analyzed (of pairs with complete DSSR data)
• Comprehensive protein-DNA binding interface analysis using 5 critical parameters
• Analysis date: {summary['dataset_info']['analysis_date'][:19]}

🚨 Critical Parameter Analysis:

{chr(10).join(sections)}

🎯 Overall Assessment:
• Average flagged parameters per structure: {fmt(summary['overall_assessment']['avg_flagged_per_structure'])}/5
• Structures with 0 flagged parameters: {summary['overall_assessment']['structures_0_flagged']}/{total_pairs}
• Structures with 1-2 flagged parameters: {summary['overall_assessment']['structures_1_2_flagged']}/{total_pairs}
• Structures with 3+ flagged parameters: {summary['overall_assessment']['structures_3plus_flagged']}/{total_pairs}

🔬 Key Scientific Insights:

Computational Prediction Quality:
{quality_line}
{groove_line}
{critical_line}

🧬 Biological Implications:
1. Protein-DNA Binding: {binding_line}
2. Structural Stability: {stability_line}
3. Research Applications: Experimental structures {"remain essential" if summary['overall_assessment']['structures_0_flagged'] == 0 else "still preferred"} for accurate analysis

📈 Most Problematic Parameter: {most_problematic}

{'=' * 80}
Generated by BioStructBenchmark X3DNA-DSSR Integration
Critical Parameters for Protein-DNA Binding Interface Analysis
{'=' * 80}
"""

    return report

def analyze_protein_dna_complexes(experimental_pdbs: List[Union[str, Path]], 
                                 predicted_pdbs: List[Union[str, Path]],
                                 output_csv: Optional[Union[str, Path]] = None) -> pd.DataFrame:
    """
    Convenience function for protein-DNA complex comparison using DSSR
    
    Args:
        experimental_pdbs: List of experimental PDB file paths
        predicted_pdbs: List of predicted PDB file paths
        output_csv: Optional path to export results as CSV
        
    Returns:
        DataFrame with analysis results
    """
    analyzer = DSSRAnalyzer()
    df, stats = analyzer.compare_structures(experimental_pdbs, predicted_pdbs)
    
    if output_csv:
        analyzer.export_results(df, output_csv)
    
    return df


if __name__ == "__main__":
    # Example usage
    import sys
    
    if len(sys.argv) < 3:
        print("Usage: python dssr.py experimental_dir predicted_dir [output.csv]")
        sys.exit(1)
    
    exp_dir = Path(sys.argv[1])
    pred_dir = Path(sys.argv[2])
    output_csv = sys.argv[3] if len(sys.argv) > 3 else None
    
    # Find PDB files
    exp_pdbs = list(exp_dir.glob("*.pdb"))
    pred_pdbs = list(pred_dir.glob("*.pdb")) + list(pred_dir.glob("*.cif"))
    
    # Run analysis
    df = analyze_protein_dna_complexes(exp_pdbs, pred_pdbs, output_csv)
    print(f"\nAnalyzed {len(df)} structures total.")