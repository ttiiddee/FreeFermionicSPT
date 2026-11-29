"""Conservative matrix error bounds, including binary64 arithmetic.

Bounds assume IEEE round-to-nearest basic arithmetic and standard BLAS error
bounds, with no overflow.  Eigensolver accuracy is measured by a posteriori
residuals; it is never assumed.  Input operator bounds are supplied separately.
"""
from dataclasses import dataclass
from functools import lru_cache
import math

import numpy as np
from scipy.linalg import eigh
from scipy.linalg.blas import dsyrk, zherk
from scipy.sparse import csr_matrix
from mpmath.ctx_iv import MPIntervalContext


class Inconclusive(ValueError):
    """A requested mathematical or numerical certificate was not obtained."""


EPS = np.finfo(float).eps  # use eps, rather than eps/2, conservatively
TINY = np.nextafter(0.0, 1.0)
IV = MPIntervalContext()
IV.dps = 45


def up(x):
    x = float(x)
    if not math.isfinite(x) or x < 0:
        raise Inconclusive("nonfinite or negative error bound")
    return math.nextafter(x * (1 + 32 * EPS) + TINY, math.inf)


def gamma(k):
    t = int(k) * EPS
    if t >= 0.01:
        raise Inconclusive("arithmetic error budget exceeds its supported range")
    return up(t / (1 - t))


def frob(a):
    """An upper bound on the norm of an exact binary64 matrix.

    A dot product avoids several temporary arrays in the usual magnitude
    range. The same standard BLAS model used for matrix products bounds its
    error; a separate absolute allowance covers gradual underflow. Extreme
    inputs retain the scaled path below. No mutable matrix is cached.
    """
    a = np.asarray(a)
    if a.size == 0:
        return 0.0
    if a.dtype in (np.dtype("float64"), np.dtype("complex128")):
        v = a.ravel(order="K")
        with np.errstate(over="ignore", invalid="ignore", under="ignore"):
            square = np.vdot(v, v)
        q = float(square.real)
        k = 8 * a.size + 16
        if np.isfinite(square) and q >= np.finfo(float).tiny * k:
            # |q - sum |a_ij|^2| <= gamma(k) sum |a_ij|^2 + k*TINY.
            # Dividing the square root by (1-gamma), rather than its square
            # root, is conservative and retains the old relative envelope.
            return up(math.sqrt(up(q + up(k * TINY))) / (1 - gamma(k)))
    if not np.all(np.isfinite(a)):
        raise Inconclusive("nonfinite matrix entry")
    largest = float(np.max(np.abs(a.real)))
    if np.iscomplexobj(a):
        largest = max(largest, float(np.max(np.abs(a.imag))))
    if largest == 0:
        return 0.0
    # Scaling avoids overflow/underflow in squares.
    ar = a.real / largest
    ai = a.imag / largest
    squared = float(np.sum(ar * ar) + np.sum(ai * ai))
    return up(largest * math.sqrt(squared) / (1 - gamma(8 * a.size + 16)))


def interval_float(x):
    lo = math.nextafter(float(x.a), -math.inf)
    hi = math.nextafter(float(x.b), math.inf)
    mid = (lo + hi) / 2
    return mid, up(max(mid - lo, hi - mid))


def exact_interval(x):
    if isinstance(x, (int, np.integer)):
        return IV.mpf(int(x))
    p, q = float(x).as_integer_ratio()
    return IV.mpf(p) / q


@lru_cache(maxsize=4096)
def _cyc(key):
    conductor, pairs = key
    re = IV.mpf(0)
    im = IV.mpf(0)
    for k, (p, q) in enumerate(pairs):
        if q <= 0:
            raise ValueError("invalid exact cyclotomic denominator")
        if p:
            theta = 2 * IV.pi * k / conductor
            re += (IV.mpf(p) / q) * IV.cos(theta)
            im += (IV.mpf(p) / q) * IV.sin(theta)
    r, er = interval_float(re)
    i, ei = interval_float(im)
    return complex(r, i), up(er + ei)


def cyclotomic(data):
    if not isinstance(data[0], int) or data[0] < 1:
        raise ValueError("invalid conductor")
    return _cyc((data[0], tuple(tuple(p) for p in data[1])))


@dataclass
class Ball:
    """A centre and an operator norm error bound; entries of centre are exact floats."""
    value: np.ndarray
    error: float = 0.0
    bound: float | None = None

    def __post_init__(self):
        self.value = np.asarray(self.value, dtype=(np.complex128 if np.iscomplexobj(self.value) else np.float64))
        if self.value.ndim != 2 or not np.all(np.isfinite(self.value)):
            raise ValueError("expected a finite two dimensional matrix")
        if not math.isfinite(self.error) or self.error < 0:
            raise ValueError("invalid matrix error")

    @property
    def shape(self):
        return self.value.shape

    @property
    def norm(self):
        return frob(self.value) if self.bound is None else self.bound

    def adjoint(self):
        return Ball(self.value.conj().T, self.error, self.bound)

    def conjugate(self):
        return Ball(self.value.conj(), self.error, self.bound)

    def __add__(self, other):
        left, right = self.value, other.value
        if left.shape != right.shape:
            raise ValueError("matrix shape mismatch")
        v = left + right
        fl, fr = frob(left), frob(right)
        nl = fl if self.bound is None else self.bound
        nr = (fr if other.bound is None else other.bound) if isinstance(other, Ball) else other.norm
        rounding = gamma(4) * (fl + fr) + TINY * (2 * v.size + 1)
        err = up(self.error + other.error + rounding)
        return Ball(v, err, min(frob(v), up(nl + nr + rounding)))

    def __sub__(self, other):
        return self + other.scale(-1)

    def scale(self, scalar, scalar_error=0.0):
        v = self.value * scalar
        f = frob(self.value)
        norm = f if self.bound is None else self.bound
        rounding = gamma(8) * abs(scalar) * f + TINY * (8 * v.size + 1)
        err = up(abs(scalar) * self.error + scalar_error * (norm + self.error) + rounding)
        return Ball(v, err, min(frob(v), up(abs(scalar) * norm + rounding)))

    def __matmul__(self, other):
        left, right = self.value, other.value
        if left.shape[1] != right.shape[0]:
            raise ValueError("matrix product shape mismatch")
        v = left @ right
        return self._enclose_product(other, v)

    def _enclose_product(self, other, value):
        """Common bound for dense and exact-zero sparse dot products."""
        left, right, v = self.value, other.value, value
        k = left.shape[1]
        # Reuse bounds only within this operation: Ball.value is mutable, so
        # a persistent norm cache would be unsafe. This preserves the same
        # arithmetic enclosure while avoiding repeated full-matrix scans.
        fl, fr = frob(left), frob(right)
        nl = fl if self.bound is None else self.bound
        nr = (fr if other.bound is None else other.bound) if isinstance(other, Ball) else other.norm
        err = up(self.error * nr + other.error * nl + self.error * other.error
                 + gamma(8 * k + 8) * fl * fr
                 + TINY * (k + 1) * max(1, v.size))
        return Ball(v, err, min(frob(v), up(nl * nr
                    + gamma(8 * k + 8) * fl * fr
                    + TINY * (k + 1) * max(1, v.size))))

    def trace_real(self):
        n = min(self.value.shape)
        value = float(np.trace(self.value).real)
        err = up(n * self.error + gamma(2 * n + 2) * float(np.sum(np.abs(np.diag(self.value)))) + TINY * (n + 1))
        return value, err


def decode_matrix(encoded):
    if not encoded:
        return Ball(np.empty((0, 0)))
    decoded = [[cyclotomic(z) for z in row] for row in encoded]
    values = np.array([[z[0] for z in row] for row in decoded])
    errors = np.array([[z[1] for z in row] for row in decoded])
    return Ball(values, frob(errors))


def kron(a, b):
    value = np.kron(a.value, b.value)
    rounding = gamma(8) * frob(a.value) * frob(b.value) + TINY * (8 * value.size + 1)
    error = up(a.error * b.norm + b.error * a.norm + a.error * b.error + rounding)
    return Ball(value, error, min(frob(value), up(a.norm * b.norm + rounding)))


def identity(n):
    return Ball(np.eye(n), 0.0, 1.0)


def sparse_left_product(a, b):
    """Multiply stored centres using their exact zeros, with the dense bound.

    CSR conversion only omits entries equal to zero; no magnitude cutoff is
    used. Each output dot product uses at most the original inner dimension,
    so the original matrix-product roundoff envelope remains valid. Input
    uncertainties are operator balls and need not share the centre's sparsity.
    The density/size test selects an algorithm, never a different matrix.
    """
    if a.shape[1] != b.shape[0]:
        raise ValueError("matrix product shape mismatch")
    if min(a.shape) < 128 or np.count_nonzero(a.value) > a.value.size // 8:
        return a @ b
    value = csr_matrix(a.value) @ b.value
    return a._enclose_product(b, value)


def gram(a, *, adjoint_left=True):
    """Enclose A* A or A A* using one Hermitian BLAS triangle.

    The other triangle is copied by exact conjugation. The full Frobenius
    rounding envelope is retained; checking only half the residual would
    undercount off-diagonal errors. No eigenvalue or symmetry is discarded.
    """
    k = a.shape[0] if adjoint_left else a.shape[1]
    n = a.shape[1] if adjoint_left else a.shape[0]
    if min(a.shape) == 0:
        value = np.zeros((n, n), complex)
    else:
        value = (zherk(1, a.value, trans=2 if adjoint_left else 0, lower=0)
                 if np.iscomplexobj(a.value) else dsyrk(1, a.value, trans=1 if adjoint_left else 0, lower=0))
        for j in range(n):
            value[j+1:, j] = value[j, j+1:].conj()
    f = frob(a.value)
    norm = f if a.bound is None else a.bound
    rounding = gamma(8*k+8)*f*f + TINY*(k+1)*max(1, value.size)
    error = up(2*a.error*norm+a.error*a.error+rounding)
    return Ball(value, error, min(frob(value), up(norm*norm+rounding)))


def checked_eigh(a):
    """Enclose A by V diag(w) V* for an exactly unitary V near returned U."""
    a = (a + a.adjoint()).scale(0.5)
    w, u = eigh(a.value, check_finite=True, driver="evr")
    ub = Ball(u)
    orth = gram(ub) - identity(len(w))
    q = up(frob(orth.value) + orth.error)
    if q >= 0.1:
        raise Inconclusive("eigenbasis orthogonality could not be verified")
    residual = Ball(a.value) @ ub - Ball(u * w)
    # Multiplication by w in the second term is rounded as well.
    r = up(frob(residual.value) + residual.error + gamma(4) * frob(u) * max(abs(w), default=0.0))
    largest = float(max(abs(w), default=0.0))
    spectral_error = up(r * math.sqrt(1 + q) + (a.norm + 3 * largest) * q + a.error)
    return w, u, spectral_error, q


def flatten(a):
    w, u, err, q = checked_eigh(a)
    gap = math.nextafter(float(np.min(np.abs(w))) - err, -math.inf)
    if gap <= 0:
        raise Inconclusive("finite output gap is not separated from the error bound")
    mass = Ball(u * np.sign(w)) @ Ball(u).adjoint()
    mass.error = up(mass.error + 3 * q + 4 * err / gap)
    mass.bound = up(1 + mass.error)
    return mass, gap, {"spectral_error": err, "orthogonality_error": q}


def spectral_window(mass, reference):
    c = (reference @ mass + mass @ reference).scale(0.5)
    w, u, err, q = checked_eigh(c)
    # A fixed grid can meet the spectrum at every candidate. Include all
    # midpoints of observed spectral gaps; a finite exact spectrum always
    # leaves an open cut, and the error envelope decides whether we resolve it.
    knots = np.unique(np.concatenate(([-1.0], w[(w > -1) & (w < 1)], [1.0])))
    midpoints = (knots[:-1] + knots[1:]) / 2
    candidates = np.unique(np.concatenate((np.arange(-7, 8, dtype=float) / 8,
                                           midpoints[(midpoints > -1) & (midpoints < 1)])))
    clearances = [float(np.min(np.abs(w - t))) for t in candidates]
    k = int(np.argmax(clearances))
    cut = float(candidates[k])
    clearance = math.nextafter(clearances[k] - err - gamma(4) * (max(abs(w), default=0.0) + 1), -math.inf)
    if clearance <= 0:
        raise Inconclusive("no spectral-window cut is separated from the error bound")
    basis = u[:, w < cut]
    if basis.shape[1] == 0:
        p = Ball(np.zeros(c.value.shape), 0.0, 0.0)
    else:
        p = Ball(basis) @ Ball(basis).adjoint()
        p.error = up(p.error + 3 * q + 4 * err / clearance)
        p.bound = up(1 + p.error)
    p.basis = basis
    # This bounds the exact low-rank product basis @ basis* before rounded
    # dense multiplication.  Both this product and the true projection have
    # rank r, so their difference has rank <=2r in the trace estimate.
    p.subspace_error = up(3 * q + 4 * err / clearance) if basis.shape[1] else 0.0
    return p, {"cut": cut, "clearance": clearance, "dimension": basis.shape[1],
               "projector_error": p.error, "spectral_error": err}


def operator_bound(value):
    """Outward min(Frobenius, sqrt(1-norm * infinity-norm)) bound.

    |Re z|+|Im z| bounds |z| without assuming a complex absolute-value
    library error estimate. All finite sums have their rounding allowance.
    """
    f = frob(value)
    absolute = np.abs(value.real)+np.abs(value.imag)
    rows = up(float(np.max(np.sum(absolute, axis=1)))/(1-gamma(2*value.shape[1]+4))
              + TINY*(2*value.shape[1]+4))
    columns = up(float(np.max(np.sum(absolute, axis=0)))/(1-gamma(2*value.shape[0]+4))
                 + TINY*(2*value.shape[0]+4))
    return min(f, up(math.sqrt(rows)*math.sqrt(columns)))


