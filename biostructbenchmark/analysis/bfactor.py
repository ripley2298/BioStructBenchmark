"""
biostructbenchmark/analysis/bfactor.py
B-factor and pLDDT confidence analysis

Scale note (review findings F14/F3 family): experimental B-factors are in
square angstrom (crystallographic displacement parameters); AlphaFold
pLDDT is a dimensionless 0-100 per-residue confidence score. The two scales
are incommensurable — a numerical difference between them is a rough proxy
for "predicted confidence vs experimental flexibility" and must not be read
as accuracy in any physical unit. Statistics derived from such differences
are documented accordingly, and are None (never zero) when the population
is empty or the variance is undefined.
"""

import json
from pathlib import Path
from typing import Dict, List, Optional, Tuple

import numpy as np
import pandas as pd
from dataclasses import dataclass, asdict

from biostructbenchmark.core.io import get_structure

# Residue key: (chain_id, hetero_flag, resseq, insertion_code) — the full
# Bio.PDB residue identity, so 100 and 100A stay distinct (review finding F15).
ResidueKey = Tuple[str, str, int, str]


@dataclass
class BFactorComparison:
    """Per-residue B-factor vs confidence comparison.

    ``residue_id`` follows the codebase convention 'chain:resseq[icode]'
    (insertion codes preserved). ``normalized_bfactor`` is the z-score of
    the experimental B-factor within the comparison population, or None
    when undefined — never a planted 0.0 placeholder.

    Scale note: experimental_bfactor is in Å², predicted_confidence is
    pLDDT (0-100); the scales are incommensurable (see module docstring).
    """
    residue_id: str
    chain_id: str
    position: int
    experimental_bfactor: float   # Å²
    predicted_confidence: float   # pLDDT (0-100)
    difference: float             # pLDDT - B-factor (proxy, see module docstring)
    normalized_bfactor: Optional[float] = None  # z-score of exp B-factor; None if undefined


@dataclass
class BFactorStatistics:
    """Summary statistics for B-factor analysis.

    Every field is None when the comparison population is empty — an empty
    analysis reports absence, never fabricated zeros (review finding F12;
    the previous version returned BFactorStatistics(0, 0, 0, 0, 0, 0)).
    ``correlation`` is None when either population has zero variance
    (undefined, previously an unguarded division by np.std).

    The mean-abs-difference fields compare B-factors (Å²) with pLDDT
    (0-100) — incommensurable scales. They quantify numeric divergence,
    not accuracy in physical units (previously mislabeled 'accuracy',
    review finding F14). Empty confidence regions report None, not 0.
    """
    mean_experimental: Optional[float]
    mean_predicted: Optional[float]
    correlation: Optional[float]
    rmsd: Optional[float]
    mean_abs_difference_high_confidence: Optional[float]
    mean_abs_difference_low_confidence: Optional[float]
    n_compared: int = 0


class BFactorAnalyzer:
    """Analyze B-factors and confidence metrics"""

    def __init__(self):
        self.plddt_thresholds = {
            'very_high': 90,
            'confident': 70,
            'low': 50
        }

    # --- extraction ---

    @staticmethod
    def _residue_key(residue) -> ResidueKey:
        """Full identity key: (chain, hetero_flag, resseq, icode).

        The previous 'chain_resseq' string key dropped insertion codes
        (100 and 100A collided) and was parsed back with a fragile
        ``res_key.split('_')`` (review finding F15).
        """
        chain_id = residue.get_parent().get_id()
        het, resseq, icode = residue.get_id()
        het = (het or ' ').strip()
        icode = (icode or ' ').strip()
        return (chain_id, het, resseq, icode)

    @staticmethod
    def _residue_label(key: ResidueKey) -> str:
        """'chain:resseq[icode]' — the codebase identifier convention."""
        chain_id, _het, resseq, icode = key
        return f"{chain_id}:{resseq}{icode}"

    def extract_bfactors_from_structure(self, structure) -> Dict[ResidueKey, float]:
        """Average B-factor per residue, keyed by full residue identity.

        Residues without atoms are skipped (an empty mean is undefined).
        """
        bfactors: Dict[ResidueKey, float] = {}
        if not structure:
            return bfactors
        for model in structure:
            for chain in model:
                for residue in chain:
                    residue_bfactors = [atom.get_bfactor() for atom in residue]
                    if not residue_bfactors:
                        continue
                    bfactors[self._residue_key(residue)] = float(np.mean(residue_bfactors))
        return bfactors

    def extract_bfactors(self, structure_path: Path) -> Dict[ResidueKey, float]:
        """Extract B-factors from a structure file.

        Returns {} when the file cannot be loaded — callers that must
        distinguish "load failed" from "no data" should use
        analyze_bfactors(), which raises instead.
        """
        structure = get_structure(structure_path)
        if not structure:
            return {}
        return self.extract_bfactors_from_structure(structure)

    # --- comparison core ---

    def compare_extractions(self, exp_bfactors: Dict[ResidueKey, float],
                            pred_bfactors: Dict[ResidueKey, float]
                            ) -> Tuple[List[BFactorComparison], BFactorStatistics]:
        """Compare two extraction results on their common residues.

        Iteration is sorted for deterministic output (the previous version
        iterated a set, so CSV row order varied run to run).
        """
        comparisons: List[BFactorComparison] = []
        common = sorted(set(exp_bfactors) & set(pred_bfactors))
        for key in common:
            chain_id, _het, resseq, _icode = key
            comparisons.append(BFactorComparison(
                residue_id=self._residue_label(key),
                chain_id=chain_id,
                position=resseq,
                experimental_bfactor=exp_bfactors[key],
                predicted_confidence=pred_bfactors[key],
                difference=pred_bfactors[key] - exp_bfactors[key],
                normalized_bfactor=None,  # filled once the population is known
            ))
        self._fill_normalized(comparisons)
        stats = self._calculate_statistics(comparisons)
        return comparisons, stats

    def _fill_normalized(self, comparisons: List[BFactorComparison]) -> None:
        """Z-score the experimental B-factors across the comparison
        population; None when variance is zero (undefined), never a
        placeholder."""
        if not comparisons:
            return
        exp_values = np.array([c.experimental_bfactor for c in comparisons])
        std = float(np.std(exp_values))
        mean = float(np.mean(exp_values))
        for c in comparisons:
            c.normalized_bfactor = (
                (c.experimental_bfactor - mean) / std if std > 1e-12 else None
            )

    def compare_bfactors(self, experimental_path: Path,
                         predicted_path: Path
                         ) -> Tuple[List[BFactorComparison], BFactorStatistics]:
        """Compare B-factors between experimental and predicted structure
        files."""
        return self.compare_extractions(self.extract_bfactors(experimental_path),
                                        self.extract_bfactors(predicted_path))

    def analyze_structures(self, observed_structure, predicted_structure
                           ) -> List[BFactorComparison]:
        """Analyze B-factors between two Bio.PDB structures (comparisons
        only; see compare_extractions for statistics)."""
        comparisons, _stats = self.compare_extractions(
            self.extract_bfactors_from_structure(observed_structure),
            self.extract_bfactors_from_structure(predicted_structure))
        return comparisons

    # --- statistics ---

    def _calculate_statistics(self, comparisons: List[BFactorComparison]) -> BFactorStatistics:
        """Summary statistics; empty population -> all-None (F12)."""
        if not comparisons:
            return BFactorStatistics(None, None, None, None, None, None,
                                     n_compared=0)

        exp_values = np.array([c.experimental_bfactor for c in comparisons])
        pred_values = np.array([c.predicted_confidence for c in comparisons])

        # Correlation of the raw values (z-scoring both sides is a no-op
        # for correlation and previously divided by a possibly-zero std
        # without a guard — review finding F14).
        exp_std = float(np.std(exp_values))
        pred_std = float(np.std(pred_values))
        if exp_std > 1e-12 and pred_std > 1e-12:
            correlation: Optional[float] = float(
                np.corrcoef(exp_values, pred_values)[0, 1])
        else:
            correlation = None  # zero variance: undefined

        differences = np.array([c.difference for c in comparisons])
        rmsd = float(np.sqrt(np.mean(differences ** 2)))

        split = float(self.plddt_thresholds['confident'])
        high_conf = [c for c in comparisons if c.predicted_confidence > split]
        low_conf = [c for c in comparisons if c.predicted_confidence <= split]
        # Mean |difference| per confidence region; None for an empty region
        # (the previous version reported a fabricated 0 there). These
        # compare incommensurable scales — see module docstring.
        high_mean_abs = (float(np.mean([abs(c.difference) for c in high_conf]))
                         if high_conf else None)
        low_mean_abs = (float(np.mean([abs(c.difference) for c in low_conf]))
                        if low_conf else None)

        return BFactorStatistics(
            mean_experimental=float(np.mean(exp_values)),
            mean_predicted=float(np.mean(pred_values)),
            correlation=correlation,
            rmsd=rmsd,
            mean_abs_difference_high_confidence=high_mean_abs,
            mean_abs_difference_low_confidence=low_mean_abs,
            n_compared=len(comparisons),
        )

    def calculate_statistics(self, comparisons: List[BFactorComparison]) -> BFactorStatistics:
        """Calculate statistics from B-factor comparisons."""
        return self._calculate_statistics(comparisons)

    def to_dataframe(self, comparisons: List[BFactorComparison]) -> pd.DataFrame:
        """Convert B-factor comparisons to pandas DataFrame.

        Column set is fixed even for an empty comparison, so exports carry
        headers rather than vanishing silently.
        """
        columns = ['residue_id', 'chain_id', 'position',
                   'experimental_bfactor', 'predicted_confidence',
                   'difference', 'normalized_bfactor']
        data = [{
            'residue_id': comp.residue_id,
            'chain_id': comp.chain_id,
            'position': comp.position,
            'experimental_bfactor': comp.experimental_bfactor,
            'predicted_confidence': comp.predicted_confidence,
            'difference': comp.difference,
            'normalized_bfactor': comp.normalized_bfactor,
        } for comp in comparisons]
        return pd.DataFrame(data, columns=columns)


def analyze_bfactors(experimental_path, predicted_path, output_dir) -> Dict:
    """Module-level entry point for B-factor vs pLDDT analysis.

    Both CLI entry points (biostructbenchmark.__main__.run_bfactor_analysis
    and biostructbenchmark.cli) import this symbol. It did not exist
    before, and the resulting ImportError was caught and downgraded to a
    silent no-op that still printed "analysis complete" — review finding
    F13.

    Runs the comparison, exports a per-residue CSV and a summary JSON into
    ``output_dir``, and returns the summary dict with population counts
    (n_experimental_residues / n_predicted_residues / n_compared /
    n_experimental_only / n_predicted_only) and the statistics block.

    Raises:
        ValueError: if either structure fails to load — a load failure must
            not masquerade as an empty comparison (F12 family).
    """
    experimental_path = Path(experimental_path)
    predicted_path = Path(predicted_path)
    output_dir = Path(output_dir)

    exp_structure = get_structure(experimental_path)
    if not exp_structure:
        raise ValueError(
            f"Could not load experimental structure: {experimental_path}")
    pred_structure = get_structure(predicted_path)
    if not pred_structure:
        raise ValueError(
            f"Could not load predicted structure: {predicted_path}")

    analyzer = BFactorAnalyzer()
    exp_bfactors = analyzer.extract_bfactors_from_structure(exp_structure)
    pred_bfactors = analyzer.extract_bfactors_from_structure(pred_structure)
    comparisons, stats = analyzer.compare_extractions(exp_bfactors, pred_bfactors)

    output_dir.mkdir(parents=True, exist_ok=True)

    csv_path = output_dir / 'bfactor_comparison.csv'
    analyzer.to_dataframe(comparisons).to_csv(csv_path, index=False)

    n_common = len(set(exp_bfactors) & set(pred_bfactors))
    summary = {
        'n_experimental_residues': len(exp_bfactors),
        'n_predicted_residues': len(pred_bfactors),
        'n_compared': n_common,
        'n_experimental_only': len(exp_bfactors) - n_common,
        'n_predicted_only': len(pred_bfactors) - n_common,
        'statistics': asdict(stats),
        'scale_note': (
            "experimental_bfactor is in square angstrom; predicted_confidence "
            "is pLDDT (0-100). The scales are incommensurable: difference "
            "statistics are divergence proxies, not accuracy in physical units."
        ),
    }

    json_path = output_dir / 'bfactor_summary.json'
    with open(json_path, 'w') as f:
        json.dump(summary, f, indent=2)

    return summary