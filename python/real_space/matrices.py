"""Sparse matrix containers shared by the algebra assembly.

Error metadata is retained for representation diagnostics; no positivity or
inertia certificate is produced by these containers.
"""
from dataclasses import dataclass
import math
import numpy as np
from scipy.sparse import csr_matrix, issparse
from .numerics import Inconclusive, TINY, gamma, up

def sparse_bound(value):
    """Outward Schur norm of an exact sparse binary64 matrix."""
    value = csr_matrix(value)
    if not value.nnz:
        return 0.
    if not np.all(np.isfinite(value.data)):
        raise Inconclusive("nonfinite sparse matrix")
    absolute = abs(value)
    rows = float(np.asarray(absolute.sum(axis=1)).max())
    columns = float(np.asarray(absolute.sum(axis=0)).max())
    allowance = gamma(8*max(value.shape)+32)
    # The absolute allowance covers gradual underflow in sums/absolute values.
    tiny = up((value.nnz+1)*TINY)
    return up(math.sqrt(up((rows+tiny)*(columns+tiny)))/(1-allowance))


@dataclass
class SparseBall:
    value: csr_matrix
    error: float = 0.
    bound: float | None = None

    def __post_init__(self):
        if issparse(self.value) and not self.value.has_canonical_format:
            raise ValueError("sparse input must have canonical, duplicate-free coordinates")
        self.value = csr_matrix(self.value, dtype=(
            np.complex128 if np.iscomplexobj(self.value) else np.float64))
        # Do not silently add duplicate entries without an arithmetic bound.
        if not self.value.has_canonical_format:
            raise ValueError("sparse input must have canonical, duplicate-free coordinates")
        if not np.all(np.isfinite(self.value.data)):
            raise ValueError("nonfinite sparse entry")
        if not math.isfinite(self.error) or self.error < 0:
            raise ValueError("invalid sparse matrix error")
        if self.bound is not None and (not math.isfinite(self.bound) or self.bound < 0):
            raise ValueError("invalid sparse norm bound")

    @property
    def shape(self):
        return self.value.shape

    @property
    def norm(self):
        return sparse_bound(self.value) if self.bound is None else self.bound

    def adjoint(self):
        return SparseBall(self.value.conj().T.tocsr(), self.error, self.bound)

    def scale(self, scalar, scalar_error=0.):
        if not np.isfinite(scalar) or not math.isfinite(scalar_error) or scalar_error < 0:
            raise ValueError("invalid sparse scalar")
        result = self.value*scalar
        rounding = up(gamma(8)*abs(scalar)*sparse_bound(self.value)
                      +(8*self.value.nnz+1)*TINY)
        return SparseBall(result, up(abs(scalar)*self.error
                          +scalar_error*(self.norm+self.error)+rounding),
                          up(abs(scalar)*self.norm+rounding))

    def __add__(self, other):
        if self.shape != other.shape:
            raise ValueError("sparse matrix shape mismatch")
        result = self.value+other.value
        rounding = up(gamma(4)*(sparse_bound(self.value)+sparse_bound(other.value))
                      +(2*self.shape[0]*self.shape[1]+1)*TINY)
        return SparseBall(result, up(self.error+other.error+rounding),
                          min(sparse_bound(result), up(self.norm+other.norm+rounding)))

    def __sub__(self, other):
        return self+other.scale(-1)

    def __matmul__(self, other):
        if self.shape[1] != other.shape[0]:
            raise ValueError("sparse product shape mismatch")
        result = self.value @ other.value
        # Products of nonnegative absolute matrices bound the entrywise
        # accumulation error; their operator norms multiply submultiplicatively.
        rounding = up(gamma(8*self.shape[1]+16)
                      *sparse_bound(self.value)*sparse_bound(other.value)
                      +(self.shape[1]+1)*max(1, self.shape[0]*other.shape[1])*TINY)
        error = up(self.error*other.norm+other.error*self.norm
                   +self.error*other.error+rounding)
        return SparseBall(result, error,
                          min(sparse_bound(result), up(self.norm*other.norm+rounding)))


