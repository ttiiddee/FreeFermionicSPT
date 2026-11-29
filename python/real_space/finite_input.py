"""Classify a supplied finite Hamiltonian relative to an explicit reference."""
from types import SimpleNamespace
import math

import numpy as np

from .backend import check_zero
from .classification import classify_finite
from .morita import MoritaReduction, ReducedComponent
from .numerics import Ball, Inconclusive, identity
from .unitarity import prepare_star_representation


def classify_hamiltonian(backend, representation, hamiltonian, *, require_involution=False,
                         max_input_dimension=1024, max_dimension=4096,
                         rtol=1e-8, atol=1e-10):
    """Read the relative finite class, retaining every GAP factor and torsion.

    ``representation.reference`` is the chosen grading e. H need not be flat;
    the existing finite reader uses inertia and the full RS-10 spectral window.
    H=e has label zero, while H=-e represents the reference graded module.
    require_involution=True checks H^2=1 and uses H directly, without spectral
    flattening; this is the numerical mass / flat-Hamiltonian fast path.
    Nonorthonormal inputs are normalized with a common positive metric for the
    full graded representation and H. Success is ordinary numerical classification,
    not a gap certificate; input matrices and the GAP basis convention are retained.
    """
    for value in (max_input_dimension, max_dimension):
        if isinstance(value, bool) or not isinstance(value, int) or value < 1:
            raise ValueError("dimension limits must be positive integers")
    if any(not math.isfinite(t) or t < 0 for t in (rtol, atol)) or max(rtol, atol) == 0:
        raise ValueError("finite nonnegative tolerances, at least one positive, are required")
    if not isinstance(require_involution, bool):
        raise ValueError("require_involution must be boolean")
    h = hamiltonian if isinstance(hamiltonian, Ball) else Ball(hamiltonian)
    n = representation.reference.shape[0]
    if representation.reference.shape != (n, n) or h.shape != (n, n):
        raise ValueError("Hamiltonian and reference must be square matrices of the same size")
    if n > max_input_dimension:
        return dict(status="resource_limit", reason="input matrix exceeds max_input_dimension",
                    required_dimension=n, max_input_dimension=max_input_dimension,
                    certified=False)
    if n == 0:
        return dict(status="empty_window", reason="no finite degrees of freedom", certified=False)
    try:
        representation, h, normalization = prepare_star_representation(
            backend, representation, h, rtol=rtol, atol=atol)
        check_zero(h-h.adjoint(), "Hamiltonian is not self-adjoint")
        if require_involution:
            check_zero(h @ h-identity(n), "mass is not an involution")
        for c in representation.clifford:
            check_zero(h @ c+c @ h, "Hamiltonian/Clifford relation fails")
        for g, u in enumerate(representation.groups):
            hc = h.conjugate() if backend.anti[g] else h
            check_zero(u @ hc-(h @ u).scale(-1 if backend.odd[g] else 1),
                       "Hamiltonian symmetry fails")
        reduction = MoritaReduction(backend, representation, max_dimension=max_input_dimension)
        components, reconstruction_bound = reduction.reduce(h)
        mismatch = reduction.reconstruction_residual
        tolerance = max(1e-7, 10*max(rtol, atol))*max(1., h.norm)
        if not math.isfinite(mismatch) or not math.isfinite(tolerance):
            return dict(status="numerical_failure", reason="nonfinite Morita reconstruction residual",
                        certified=False)
        if mismatch > tolerance:
            return dict(status="unresolved", reason="Morita reconstruction mismatch",
                        reconstruction_error=mismatch, reconstruction_tolerance=tolerance,
                        reconstruction_error_bound=reconstruction_bound,
                        certified=False)
        present = {component.algebra.component for component in components}
        for algebra in reduction.algebras:
            if algebra.component not in present:
                components.append(ReducedComponent(algebra, Ball(np.empty((0, 0))),
                                  np.array([], dtype=int), np.array([], dtype=int)))
        result = classify_finite(backend, SimpleNamespace(components=components),
                                 max_dimension=max_dimension, rtol=rtol, atol=atol,
                                 flat=require_involution)
    except Inconclusive as error:
        return dict(status="unresolved", reason=str(error), certified=False)
    except np.linalg.LinAlgError as error:
        return dict(status="numerical_failure", reason=str(error), certified=False)
    except MemoryError:
        return dict(status="resource_limit", reason="finite matrix allocation failed", certified=False)
    result.update(input_dimension=n, reconstruction_error=mismatch,
                  reconstruction_error_bound=reconstruction_bound,
                  coordinate_basis="complete-wa-reference-grading", finite_only=True,
                  normalization=normalization)
    return result
