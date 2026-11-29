"""Input models and onsite Clifford/Morita extension.

Global bounds are optional metadata for the numerical hemisphere entry point.
No safe scale, endpoint average, or gap certificate is computed here.
"""
from dataclasses import dataclass, field
from itertools import product, permutations
import math
from typing import Callable, Iterable
import numpy as np
from .backend import Backend, FiniteRepresentation, check_zero
from .numerics import (Ball, IV, exact_interval, interval_float, identity,
                       kron, frob, up)

@dataclass(frozen=True)
class BulkBounds:
    norm: float
    gap: float
    row_sum: float
    first_moment: float
    propagation: float
    justification: str
    query_error: float = 0.0
    dirac_commutator: float | None = None
    dirac_square_cover: tuple[tuple[float, float], ...] | None = None
    dirac_bounds_justification: str = ""

    def __post_init__(self):
        for key in ("norm", "gap", "row_sum", "first_moment", "propagation", "query_error"):
            if not math.isfinite(getattr(self, key)) or getattr(self, key) < 0:
                raise ValueError(f"invalid bulk bound: {key}")
        if self.gap <= 0 or self.norm < self.gap or self.row_sum < self.gap:
            raise ValueError("positive, consistent bulk norm and gap bounds are required")
        if not self.justification.strip():
            raise ValueError("record the source of the GLOBAL bulk bounds")
        if self.dirac_commutator is not None and (
                not math.isfinite(self.dirac_commutator) or self.dirac_commutator < 0):
            raise ValueError("invalid global Dirac commutator bound")
        if self.dirac_square_cover is not None:
            rows = tuple(tuple(row) for row in self.dirac_square_cover)
            if not rows or any(len(row) != 2 or any(not math.isfinite(v) or v < 0 for v in row) for row in rows):
                raise ValueError("Dirac square cover requires nonnegative finite (a,b) pairs")
            object.__setattr__(self, "dirac_square_cover", rows)
        if (self.dirac_commutator is not None or self.dirac_square_cover is not None) and not self.dirac_bounds_justification.strip():
            raise ValueError("record the source of the GLOBAL Dirac commutator/square certificate")


@dataclass
class LatticeModel:
    reference: np.ndarray | Ball
    generators: list
    sites_in_ball: Callable[[float], Iterable[tuple]]
    neighbors: Callable[[tuple], Iterable[tuple]]
    block: Callable[[tuple, tuple], np.ndarray | Ball]
    bounds: BulkBounds | None = None
    structure_error: float = 0.0
    name: str = "local-query model"


def integer_lattice(dimension, offsets):
    """Geometry helper.  Finite offsets specify all possibly nonzero blocks."""
    if dimension < 0 or any(len(o) != dimension for o in offsets):
        raise ValueError("invalid lattice dimension or offsets")
    offsets = list(dict.fromkeys(tuple(o) for o in offsets))
    for o in offsets:
        if tuple(-x for x in o) not in offsets:
            raise ValueError("hopping offsets must be symmetric")

    def sites(radius):
        if dimension == 0:
            yield ()
            return
        extent = math.ceil(radius)
        numerator, denominator = float(radius).as_integer_ratio()
        for x in product(range(-extent, extent + 1), repeat=dimension):
            # Compare with the exact supplied binary64 radius, including
            # lattice points near the sphere where radius**2 can round.
            if sum(c * c for c in x) * denominator**2 <= numerator**2:
                yield x

    def neighbors(x):
        return [tuple(a + b for a, b in zip(x, o)) for o in offsets]

    return sites, neighbors


def exterior_clifford(n):
    """Binary wedge order, with column vectors and creation on the left."""
    size = 1 << n
    grade = np.diag([(-1) ** mask.bit_count() for mask in range(size)])
    plus, minus = [], []
    for j in range(n):
        creation = np.zeros((size, size))
        for mask in range(size):
            if not (mask & (1 << j)):
                creation[mask | (1 << j), mask] = (-1) ** ((mask & ((1 << j) - 1)).bit_count())
        plus.append(Ball(creation + creation.T, 0, 1))
        minus.append(Ball(-1j * (creation - creation.T), 0, 1))
    return Ball(grade, 0, 1), plus, minus


def exterior_action(r):
    """Exterior powers with interval evaluation of each minor."""
    n = len(r.value)
    subsets = [tuple(j for j in range(n) if mask & (1 << j)) for mask in range(1 << n)]
    out = np.zeros((1 << n, 1 << n), complex)
    errors = np.zeros(out.shape)
    for i, rows in enumerate(subsets):
        for j, cols in enumerate(subsets):
            if len(rows) != len(cols):
                continue
            if not rows:
                out[i, j] = 1
                continue
            value = IV.mpf(0)
            for perm in permutations(range(len(rows))):
                inversions = sum(perm[a] > perm[b] for a in range(len(perm)) for b in range(a + 1, len(perm)))
                term = IV.mpf((-1) ** inversions)
                for a, b in enumerate(perm):
                    z = r.value[rows[a], cols[b]]
                    if abs(z.imag) > r.error:
                        raise ValueError("spatial action must be real")
                    term *= exact_interval(z.real) + IV.mpf([-r.error, r.error])
                value += term
            out[i, j], errors[i, j] = interval_float(value)
    return Ball(out, frob(errors), up(1 + frob(errors)))


class BottMap:
    """Onsite Morita extension, retaining the full physical and Clifford actions."""

    def __init__(self, backend, model):
        self.backend, self.model = backend, model
        self.n = backend.dimension
        self.e = model.reference if isinstance(model.reference, Ball) else Ball(model.reference, model.structure_error)
        self.m = len(self.e.value)
        if self.e.value.shape != (self.m, self.m):
            raise ValueError("reference must be square")
        self.e.bound = up(1 + self.e.error)
        self.source_groups = backend.complete_groups(model.generators, self.m, model.structure_error)
        check_zero(self.e - self.e.adjoint(), "source reference must be self-adjoint")
        check_zero(self.e @ self.e - identity(self.m), "source reference must be an involution")
        self.grade, plus, minus = exterior_clifford(self.n)
        self.reference = kron(self.grade, self.e)
        self.reference.bound = up(1 + self.reference.error)
        self.plus = [kron(c, identity(self.m)) for c in plus]
        self.retained = [kron(c, identity(self.m)) for c in minus]
        self.size = (1 << self.n) * self.m
        self.groups = []
        for g in range(backend.order):
            source = self.source_groups[g]
            ec = self.e.conjugate() if backend.anti[g] else self.e
            check_zero(source @ ec - (self.e @ source).scale(-1 if backend.odd[g] else 1),
                       "source reference symmetry fails")
            ext = exterior_action(backend.spatial_action[g])
            if backend.odd[g]:
                ext = self.grade @ ext
            self.groups.append(kron(ext, source))


@dataclass
class Result:
    status: str
    label: dict | None = None
    finite_system: object | None = None
    diagnostics: dict = field(default_factory=dict)

    def summary(self):
        return dict(status=self.status, label=self.label, diagnostics=self.diagnostics)


def json_safe(value):
    """Convert numerical diagnostics to JSON values for the CLI and GAP."""
    if isinstance(value, dict):
        return {str(k): json_safe(v) for k, v in value.items()}
    if isinstance(value, (list, tuple)):
        return [json_safe(v) for v in value]
    if isinstance(value, np.generic):
        return json_safe(value.item())
    if isinstance(value, float) and not math.isfinite(value):
        return None
    return value


def classify_real_space(backend, model, *, R, **options):
    """Numerical upper-hemisphere classification at the specified radius R."""
    from .hemisphere import classify_real_space as classify
    return classify(backend, model, R=R, **options)
