"""Graded module inventories and Reynolds intertwiners, including antiunitarity.

Canonical simple modules and component labels come from the exact GAP export.
These routines identify representations; the relative RS-10 module remains
the classifier, including its two-torsion information.
"""
from dataclasses import dataclass
import math

import numpy as np

from .backend import FiniteRepresentation
from .numerics import Ball, Inconclusive, IV, exact_interval, interval_float, gram, up, frob, identity


def averaged_intertwiner(backend, source, target, seed):
    """Orthogonally average Hom_C(source,target) onto graded A-intertwiners.

    The finite Clifford conjugations commute as maps on Hom. The group
    normalizes this projection and the reference-grading projection. For an
    antiunitary g the correct term is U_target conjugate(Z) U_source*.
    Projective phases cancel because both modules use the SAME multiplier.
    """
    z = seed if isinstance(seed, Ball) else Ball(seed)
    if z.shape != (target.reference.shape[0], source.reference.shape[0]):
        raise ValueError("intertwiner seed has incompatible source/target dimensions")
    if len(source.clifford) != backend.dimension or len(target.clifford) != backend.dimension:
        raise ValueError("incompatible Clifford modules")
    for ct, cs in zip(target.clifford, source.clifford):
        z = (z+ct @ z @ cs).scale(.5)
    z = (z+target.reference @ z @ source.reference).scale(.5)
    result = Ball(np.zeros(z.shape, complex))
    for g in range(backend.order):
        zg = z.conjugate() if backend.anti[g] else z
        result = result+target.groups[g] @ zg @ source.groups[g].adjoint()
    scalar, error = interval_float(1/exact_interval(backend.order))
    return result.scale(scalar, error)


@dataclass
class ModuleDecomposition:
    basis: Ball
    summands: list
    inventory: list
    attempts: int


def _normalized_simple_intertwiner(z):
    """Normalize an enclosed exact simple intertwiner using graded Schur."""
    d = z.shape[1]
    trace, error = gram(z).trace_real()
    low = (exact_interval(trace)-exact_interval(error))/d
    high = (exact_interval(trace)+exact_interval(error))/d
    if float(low.a) <= 0:
        return None
    interval = IV.mpf([math.nextafter(float(low.a), -math.inf),
                       math.nextafter(float(high.b), math.inf)])
    scale, se = interval_float(1/IV.sqrt(interval))
    return z.scale(scale, se)


def decompose_graded_module(backend, representation, *, max_dimension=1024,
                            max_attempts=8, random_seed=20261030, _canonical=None,
                            refine_intertwiners=True):
    """Construct one simple graded submodule at a time by averaging.

    This is suitable for a site orbit or a small finite representation. The
    exact multiplicities are isolated by GAP-probe traces before searching.
    A nonzero averaged map from a simple module is injective and Z*Z is a
    positive real scalar by graded Schur's lemma. Scalar interval normalization
    therefore encloses an exact isometric intertwiner. Numerical deflation
    only chooses the next seed, which is then averaged again. A final Gram
    bound encloses a unitary intertwiner: the polar correction commutes with
    the source algebra and grading. Thus deflation errors do not accumulate
    exponentially and no numerical orthogonality is assumed exact.
    An optional second average treats the normalized floating centre as a NEW
    exact seed. Its projection and Schur normalization are certified afresh;
    this may avoid amplifying errors by a small initial random projection.
    It does not assert that the old uncertain intertwiner has zero error.
    A failed proposal budget returns inconclusive, never absence of a module.
    """
    n = representation.reference.shape[0]
    if n > max_dimension:
        raise Inconclusive("explicit module decomposition exceeds its dimension budget")
    inventory = backend.module_multiplicities(representation)
    rng = np.random.default_rng(random_seed)
    basis = Ball(np.empty((n, 0), complex), 0, 0)
    summands, attempts = [], 0
    for entry in inventory:
        component = entry["component"]
        # An assembly may reuse canonical representations it has already
        # decoded and checked for this backend. No mutable global cache is kept.
        simple = backend.canonical_representation(component) if _canonical is None else _canonical[component]
        d = simple.reference.shape[0]
        if 2*d != entry["simple_real_dimension"]:
            raise Inconclusive("exported canonical model is not the indicated simple module")
        counts = ((1, entry["positive"]), (-1, entry["negative"])) if entry["parity_pair"] else ((1, entry["total"]),)
        for parity, count in counts:
            source = FiniteRepresentation(simple.reference if parity == 1 else simple.reference.scale(-1),
                                          simple.clifford, simple.groups)
            for _ in range(count):
                accepted = None
                for _ in range(max_attempts):
                    attempts += 1
                    raw = rng.normal(size=(n, d))+1j*rng.normal(size=(n, d))
                    if basis.shape[1]:
                        raw -= basis.value @ (basis.value.conj().T @ raw)
                    seed = Ball(raw/np.linalg.norm(raw))
                    z = averaged_intertwiner(backend, source, representation, seed)
                    accepted = _normalized_simple_intertwiner(z)
                    if accepted is None:
                        continue
                    break
                if accepted is None:
                    raise Inconclusive("Reynolds proposals did not isolate a nonzero simple intertwiner")
                initial_error = accepted.error
                refined_accepted = False
                if refine_intertwiners:
                    # A new exact binary64 seed is allowed to differ from the
                    # previous exact embedding. All representation uncertainty
                    # is included by the fresh average and normalization.
                    try:
                        proposal = averaged_intertwiner(
                            backend, source, representation, Ball(accepted.value))
                        refined = _normalized_simple_intertwiner(proposal)
                    except Inconclusive:
                        refined = None
                    if refined is not None and refined.error < accepted.error:
                        accepted = refined
                        refined_accepted = True
                start = basis.shape[1]
                # For horizontal concatenation ||[E1 E2]|| is bounded by
                # sqrt(||E1||^2+||E2||^2), not their sum. Each column block
                # still encloses its own exact averaged intertwiner.
                error = up(math.hypot(basis.error, accepted.error))
                if error >= .1:
                    raise Inconclusive("explicit module basis exhausted its numerical error budget")
                basis = Ball(np.column_stack((basis.value, accepted.value)), error)
                summands.append({"component": component, "parity": parity,
                                 "start": start, "stop": start+d,
                                 "intertwiner_error": accepted.error,
                                 "initial_intertwiner_error": initial_error,
                                 "refined_intertwiner": refined_accepted})
    if basis.shape != (n, n):
        raise Inconclusive("simple-module decomposition did not cover the representation")
    # First bound the norm of the stored centre through its Gram matrix.
    # Using its Frobenius norm here would introduce an avoidable sqrt(n)
    # amplification of every intertwiner error.
    residual = gram(Ball(basis.value))-identity(n)
    center_q = up(frob(residual.value)+residual.error)
    center_norm = up(math.sqrt(1+center_q))
    q = up(center_q+2*center_norm*basis.error+basis.error**2)
    if q >= .1:
        raise Inconclusive("averaged simple embeddings are not certified independent")
    error = up(basis.error+q/(1+math.sqrt(1-q)))
    basis = Ball(basis.value, error, up(1+error))
    return ModuleDecomposition(basis, summands, inventory, attempts)


def site_orbits(permutations):
    """Exact combinatorial orbits, with no assertion about hopping decoupling."""
    if not permutations:
        raise ValueError("a finite site action is required")
    count = len(permutations[0])
    if any(sorted(p) != list(range(count)) for p in permutations):
        raise ValueError("invalid site permutations")
    remaining = set(range(count))
    orbits = []
    while remaining:
        seed = min(remaining)
        orbit, pending = {seed}, [seed]
        for i in pending:
            for p in permutations:
                if p[i] not in orbit:
                    orbit.add(p[i])
                    pending.append(p[i])
        remaining.difference_update(orbit)
        orbits.append(tuple(sorted(orbit)))
    return orbits


def restrict_site_representation(representation, orbit):
    """Restrict onsite/permutation operators to one complete site orbit."""
    from .structured import SiteOperator
    locations = {site: i for i, site in enumerate(orbit)}
    def restrict(operator):
        if not isinstance(operator, SiteOperator):
            raise ValueError("orbit restriction requires structured site operators")
        try:
            permutation = [locations[int(operator.permutation[i])] for i in orbit]
        except KeyError as error:
            raise ValueError("selected sites are not invariant under the representation") from error
        return SiteOperator(permutation, operator.local)
    return FiniteRepresentation(restrict(representation.reference),
                                [restrict(c) for c in representation.clifford],
                                [restrict(g) for g in representation.groups])
