"""Real-space classification by a finite upper-hemisphere Hamiltonian.

The public computation is numerical by default. Legacy endpoint-average,
safe-window, continuation, and certificate code is kept in the research archive.
"""
from .backend import Backend, FiniteRepresentation
from .core import BulkBounds, LatticeModel, BottMap, Result, integer_lattice
from .numerics import Ball, Inconclusive
from .parameterization import HemisphereParameterization
from .hemisphere import FiniteSystem, assemble_hemisphere, classify_real_space
from .classification import classify_finite
from .finite_input import classify_hamiltonian

__version__ = '0.2.1'
__all__ = ['Backend', 'FiniteRepresentation', 'BulkBounds', 'LatticeModel',
           'BottMap', 'Result', 'integer_lattice', 'Ball', 'Inconclusive',
           'HemisphereParameterization', 'FiniteSystem', 'assemble_hemisphere',
           'classify_finite', 'classify_hamiltonian', 'classify_real_space']
