"""Orbit-local site permutations and internal operators."""
import numpy as np
from .numerics import Ball, TINY, gamma, frob, up

class SiteOperator:
    """A site permutation tensored with one small, possibly rectangular, block.

    ``value`` materializes a dense matrix only for explicit export/validation.
    Multiplication by a Ball acts on its columns without that allocation.
    """
    def __init__(self, permutation, local):
        self.permutation = np.asarray(permutation, dtype=int)
        self.local = local
        self.count = len(self.permutation)
        if sorted(self.permutation.tolist()) != list(range(self.count)):
            raise ValueError("invalid site permutation")
        self.shape = (self.count * local.value.shape[0], self.count * local.value.shape[1])
        self.error = local.error

    @property
    def norm(self):
        return self.local.norm

    @property
    def value(self):
        out = np.zeros(self.shape, complex)
        d, c = self.local.value.shape
        for source, target in enumerate(self.permutation):
            out[target*d:(target+1)*d, source*c:(source+1)*c] = self.local.value
        return out

    def dense(self):
        return Ball(self.value, self.error, self.norm)

    def adjoint(self):
        return SiteOperator(np.argsort(self.permutation), self.local.adjoint())

    def conjugate(self):
        return SiteOperator(self.permutation, self.local.conjugate())

    def scale(self, scalar, scalar_error=0.0):
        return SiteOperator(self.permutation, self.local.scale(scalar, scalar_error))

    def __add__(self, other):
        return self.dense() + (other.dense() if isinstance(other, SiteOperator) else other)

    def __sub__(self, other):
        return self + other.scale(-1)

    def __matmul__(self, other):
        if isinstance(other, SiteOperator):
            if self.count != other.count:
                raise ValueError("incompatible site actions")
            return SiteOperator(self.permutation[other.permutation], self.local @ other.local)
        if self.shape[1] != other.value.shape[0]:
            raise ValueError("structured matrix product shape mismatch")
        d, c = self.local.value.shape
        columns = other.value.shape[1]
        source = other.value.reshape(self.count, c, columns)
        # Each scalar dot product has length c, not the full lattice size.
        local_result = self.local.value @ source.transpose(1, 0, 2).reshape(c, -1)
        result = np.empty((self.count, d, columns), complex)
        result[self.permutation] = local_result.reshape(d, self.count, columns).transpose(1, 0, 2)
        result = result.reshape(self.shape[0], columns)
        rounding = (gamma(8*c+8)*frob(self.local.value)*frob(other.value)
                    + TINY*(c+1)*max(1, result.size))
        error = up(self.error*other.norm + other.error*self.norm + self.error*other.error + rounding)
        return Ball(result, error, min(frob(result), up(self.norm*other.norm+rounding)))

    def trace_product(self, other):
        product = self @ other
        return product.trace_complex()

    def trace_complex(self):
        product = self
        fixed = int(np.count_nonzero(product.permutation == np.arange(self.count)))
        a = product.local
        trace = complex(np.trace(a.value))
        error = up(len(a.value)*a.error + gamma(2*len(a.value)+2)*float(np.sum(np.abs(np.diag(a.value)))))
        return fixed*trace, up(fixed*error + gamma(4)*fixed*abs(trace))


