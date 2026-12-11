"""
biostructbenchmark.analysis
Analysis modules for structure comparison
"""

# Import analysis classes
from .bfactor import BFactorAnalyzer, BFactorComparison, BFactorStatistics
from .secondary import SecondaryStructureAnalyzer, SecondaryStructure
from .consensus import ConsensusAnalyzer, ConsensusError
from .mutations import MutationAnalyzer, Mutation
from .hbond import HBondAnalyzer, HydrogenBond, HBondComparison, HBondStatistics

# Conditional import for PCA (requires the optional [pca] extra: scikit-learn).
# Without it the rest of the analysis package must still import; the PCA
# symbols are None and callers should check before use.
try:
    from .pca import PCAAnalyzer, PCAResult, StructureOutlier, ResidueOutlier
    _pca_available = True
except ImportError:
    _pca_available = False
    PCAAnalyzer = None
    PCAResult = None
    StructureOutlier = None
    ResidueOutlier = None

# Conditional import for CURVES+ (may not have executable)
try:
    from .curves import CurvesAnalyzer, CurvesParameters, HydrogenBond
    _curves_available = True
except (ImportError, RuntimeError):
    _curves_available = False
    CurvesAnalyzer = None
    CurvesParameters = None
    HydrogenBond = None

__all__ = [
    # B-factor analysis
    'BFactorAnalyzer',
    'BFactorComparison', 
    'BFactorStatistics',
    
    # Secondary structure
    'SecondaryStructureAnalyzer',
    'SecondaryStructure',
    
    # Consensus errors
    'ConsensusAnalyzer',
    'ConsensusError',
    
    # Mutations
    'MutationAnalyzer',
    'Mutation',
    
    # PCA analysis
    'PCAAnalyzer',
    'PCAResult',
    'StructureOutlier',
    'ResidueOutlier',
    
    # Hydrogen bond analysis
    'HBondAnalyzer',
    'HydrogenBond',
    'HBondComparison',
    'HBondStatistics',
]

# Add CURVES+ if available
if _curves_available:
    __all__.extend([
        'CurvesAnalyzer',
        'CurvesParameters',
        'HydrogenBond'
    ])