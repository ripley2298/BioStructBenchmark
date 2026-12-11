"""
biostructbenchmark/analysis/secondary.py
Secondary structure analysis using a simplified backbone-dihedral assignment

An earlier version of this module was a stub: _assign_structure() returned 'L'
(loop) for every residue with a hardcoded confidence of 0.8, so
compare_structures() reported ~100% "accuracy" by comparing 'L' to 'L'
(review finding: F4). This version computes backbone dihedrals (phi/psi) and
assigns helix/sheet/loop from fixed windows, or '?' when the geometry is not
computable.

Honesty notes:
  - This is a phi/psi heuristic, NOT DSSP: there are no hydrogen-bond
    energetics, and chain-adjacency (not H-bond topology) supplies the
    neighbouring residues for phi/psi. Borderline residues can differ from a
    full DSSP assignment.
  - Residues whose dihedral geometry cannot be computed are reported as '?'
    and excluded from accuracy denominators — they are never counted as loop.
  - ``confidence`` reports the dihedral evidence behind the assignment
    (1.0 = both phi and psi, 0.5 = one of them), not a calibrated probability.
"""

from pathlib import Path
from typing import Dict, List, Optional, Tuple, Set
from dataclasses import dataclass
import numpy as np
import pandas as pd

from biostructbenchmark.core.io import get_structure

# Simplified phi/psi assignment windows, in degrees.
# (alpha-helix and beta-sheet regions, widened from ideal values to cover
# real distortions; the psi windows for sheet include the negative band
# reached by some antiparallel strands.)
HELIX_PHI = (-100.0, -30.0)
HELIX_PSI = (-70.0, -10.0)
SHEET_PHI = (-180.0, -45.0)
SHEET_PSI_POSITIVE = (45.0, 180.0)
SHEET_PSI_NEGATIVE = (-180.0, -140.0)

BACKBONE_ATOMS = ('N', 'CA', 'C', 'O')


@dataclass
class SecondaryStructure:
    """Container for secondary structure assignment"""
    residue_id: str
    chain_id: str
    position: int
    structure_type: str  # 'H' (helix), 'E' (sheet), 'L' (loop), '?' (undetermined)
    confidence: float    # fraction of dihedral evidence: 1.0 (phi+psi) or 0.5 (one)
    icode: str = ' '     # insertion code, preserved so 100 and 100A stay distinct


def _dihedral(p0, p1, p2, p3) -> Optional[float]:
    """Signed dihedral angle (degrees, IUPAC convention, cis = 0) defined by
    four points (numpy arrays); None for a degenerate central axis.

    Projection formula, verified against analytic ground truth: points placed
    on a cylinder around the p1->p2 axis at angles alpha and beta have
    dihedral degrees(beta - alpha); worst error < 1e-6 over 500 random
    well-conditioned cases (tests/test_review_fixes_rgr.py).

    Do NOT replace with Bio.PDB.vectors.calc_dihedral: it returns radians
    (docstring: "] -pi, pi]") and its sign logic (``if cb.angle(w) > 0.001:
    angle = -angle``) flips the sign essentially unconditionally, disagreeing
    with the analytic truth by up to ~176 degrees on well-conditioned inputs.
    An earlier version of this function used unnormalised plane normals,
    which produced angles unrelated to the true dihedral.
    """
    b0 = p0 - p1
    b1 = p2 - p1
    b2 = p3 - p2

    norm_b1 = np.linalg.norm(b1)
    if norm_b1 < 1e-9:
        return None  # Degenerate central axis: undefined, not nan

    b1 = b1 / norm_b1
    # Project b0 and b2 into the plane perpendicular to the central axis
    v = b0 - np.dot(b0, b1) * b1
    w = b2 - np.dot(b2, b1) * b1
    x = np.dot(v, w)
    y = np.dot(np.cross(b1, v), w)
    return float(np.degrees(np.arctan2(y, x)))


def _in_window(value: float, window: Tuple[float, float]) -> bool:
    lo, hi = window
    return lo <= value <= hi


class SecondaryStructureAnalyzer:
    """Simplified secondary structure assignment from backbone dihedrals"""

    def __init__(self):
        # Kept for introspection/compatibility; the windows actually used are
        # the module-level HELIX_*/SHEET_* constants above.
        self.phi_psi_ranges = {
            'helix': (HELIX_PHI[0], HELIX_PHI[1], HELIX_PSI[0], HELIX_PSI[1]),
            'sheet': (SHEET_PHI[0], SHEET_PHI[1], SHEET_PSI_POSITIVE[0], SHEET_PSI_POSITIVE[1]),
            'loop': None  # Everything else with computable geometry
        }

    def analyze(self, structure_path: Path) -> List[SecondaryStructure]:
        """Analyze secondary structure of a protein structure file"""
        structure = get_structure(structure_path)
        if not structure:
            return []
        return self.analyze_structure(structure)

    def analyze_structure(self, structure) -> List[SecondaryStructure]:
        """Analyze secondary structure of a Bio.PDB structure.

        Only residues with a complete protein backbone (N, CA, C, O) are
        assigned; nucleotides, waters, ligands and incomplete residues are
        skipped rather than labelled 'L'.
        """
        assignments = []
        for model in structure:
            for chain in model:
                residues = list(chain)
                for idx, residue in enumerate(residues):
                    assigned = self._assign_with_neighbours(residue,
                                                            _predecessor(residues, idx),
                                                            _successor(residues, idx))
                    if assigned is None:
                        continue
                    structure_type, confidence = assigned
                    het, resseq, icode = residue.get_id()
                    icode = (icode or ' ').strip()
                    assignments.append(SecondaryStructure(
                        residue_id=f"{residue.get_resname().strip()}_{resseq}{icode}",
                        chain_id=chain.get_id(),
                        position=resseq,
                        structure_type=structure_type,
                        confidence=confidence,
                        icode=icode
                    ))
        return assignments

    def _assign_with_neighbours(self, residue, prev_residue, next_residue
                                ) -> Optional[Tuple[str, float]]:
        """Assign (type, confidence) for one residue, or None if not assignable.

        phi(i) = C(i-1)-N(i)-CA(i)-C(i);  psi(i) = N(i)-CA(i)-C(i)-N(i+1).
        """
        try:
            coords = {name: residue[name].get_coord() for name in BACKBONE_ATOMS}
        except KeyError:
            return None  # Not a (complete) protein backbone residue

        phi = None
        psi = None

        if prev_residue is not None:
            try:
                c_prev = prev_residue['C'].get_coord()
                phi = _dihedral(c_prev, coords['N'], coords['CA'], coords['C'])
            except KeyError:
                phi = None

        if next_residue is not None:
            try:
                n_next = next_residue['N'].get_coord()
                psi = _dihedral(coords['N'], coords['CA'], coords['C'], n_next)
            except KeyError:
                psi = None

        if phi is None and psi is None:
            return ('?', 0.0)  # Geometry not computable: undetermined, never 'L'

        ss_type = self._classify(phi, psi)
        confidence = 1.0 if (phi is not None and psi is not None) else 0.5
        return (ss_type, confidence)

    @staticmethod
    def _classify(phi: Optional[float], psi: Optional[float]) -> str:
        """Classify from whichever dihedrals are available.

        With no dihedral evidence at all, returns '?' — never 'L'. An
        earlier version returned 'L' here, which is the exact stub behavior
        this module replaced (review finding F4): looping-by-default turns
        unknown geometry into a measured-looking assignment.
        """
        if phi is None and psi is None:
            return '?'
        if phi is not None and _in_window(phi, HELIX_PHI) and \
                psi is not None and _in_window(psi, HELIX_PSI):
            return 'H'
        if phi is not None and _in_window(phi, SHEET_PHI):
            if psi is not None and (_in_window(psi, SHEET_PSI_POSITIVE) or
                                    _in_window(psi, SHEET_PSI_NEGATIVE)):
                return 'E'
        return 'L'

    # Kept as an alias for the previous (stub) private name.
    def _assign_structure(self, residue) -> str:
        """Deprecated stub-compatibility shim.

        The old signature assigned a type from a single residue with no
        neighbours; that is exactly the stub this module replaced. Prefer
        analyze_structure(), which uses backbone dihedrals. This shim returns
        '?' rather than the old fabricated 'L'.
        """
        assigned = self._assign_with_neighbours(residue, None, None)
        return assigned[0] if assigned else '?'

    def compare_structures(self, observed_ss: List[SecondaryStructure],
                           predicted_ss: List[SecondaryStructure]) -> Dict:
        """Compare secondary structure assignments between two structures.

        Accuracy is computed over the population where BOTH structures have a
        determined assignment ('H'/'E'/'L'); '?' entries are reported as
        undetermined and excluded from the denominator, so an unassignable
        region can never inflate accuracy.
        """

        # Create position maps (insertion-code aware)
        obs_map = {(ss.chain_id, ss.position, ss.icode.strip()): ss.structure_type
                   for ss in observed_ss}
        pred_map = {(ss.chain_id, ss.position, ss.icode.strip()): ss.structure_type
                    for ss in predicted_ss}

        # Find common positions
        common_positions = set(obs_map.keys()) & set(pred_map.keys())

        if not common_positions:
            return {'accuracy': None, 'total': 0, 'correct': 0,
                    'undetermined': 0, 'by_type': {}}

        determined = {pos for pos in common_positions
                      if obs_map[pos] in ('H', 'E', 'L') and pred_map[pos] in ('H', 'E', 'L')}
        undetermined = len(common_positions) - len(determined)

        if not determined:
            # No position has a determined assignment on both sides: accuracy
            # is undefined, not 0.0 (review finding: F12 zero-on-undefined).
            return {'accuracy': None, 'total': 0, 'correct': 0,
                    'undetermined': undetermined, 'by_type': {}}

        correct = sum(1 for pos in determined if obs_map[pos] == pred_map[pos])
        accuracy = correct / len(determined)

        return {
            'accuracy': accuracy,
            'total': len(determined),
            'correct': correct,
            'undetermined': undetermined,
            'by_type': self._analyze_by_type(obs_map, pred_map, determined)
        }

    def _analyze_by_type(self, obs_map: Dict, pred_map: Dict, determined: Set) -> Dict:
        """Analyze accuracy by secondary structure type (observed side)"""
        type_stats = {'H': {'total': 0, 'correct': 0},
                     'E': {'total': 0, 'correct': 0},
                     'L': {'total': 0, 'correct': 0}}

        for pos in determined:
            obs_type = obs_map[pos]

            if obs_type in type_stats:
                type_stats[obs_type]['total'] += 1
                if obs_type == pred_map[pos]:
                    type_stats[obs_type]['correct'] += 1

        # Calculate accuracies
        for ss_type in type_stats:
            total = type_stats[ss_type]['total']
            if total > 0:
                type_stats[ss_type]['accuracy'] = type_stats[ss_type]['correct'] / total
            else:
                # No residues of this type on the observed side: undefined,
                # not 0.0.
                type_stats[ss_type]['accuracy'] = None

        return type_stats

    def comparison_to_dataframe(self, comparison: Dict) -> pd.DataFrame:
        """Convert secondary structure comparison to pandas DataFrame"""
        data = [
            {'metric': 'overall_accuracy', 'value': comparison['accuracy']},
            {'metric': 'total_residues', 'value': comparison['total']},
            {'metric': 'correct_predictions', 'value': comparison['correct']},
            {'metric': 'undetermined_residues', 'value': comparison.get('undetermined', 0)},
        ]

        # Add by-type accuracies
        for ss_type, stats in comparison['by_type'].items():
            data.append({
                'metric': f'{ss_type}_accuracy',
                'value': stats['accuracy']
            })
            data.append({
                'metric': f'{ss_type}_total',
                'value': stats['total']
            })

        return pd.DataFrame(data)


def _predecessor(residues: List, idx: int):
    """Previous residue in the chain list, or None."""
    return residues[idx - 1] if idx > 0 else None


def _successor(residues: List, idx: int):
    """Next residue in the chain list, or None."""
    return residues[idx + 1] if idx + 1 < len(residues) else None