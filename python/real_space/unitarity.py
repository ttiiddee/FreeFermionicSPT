"""One positive metric for a finite graded representation and its Hamiltonian.

The fallback is numerical. It changes the basis of every operator together,
including the conjugate basis on the right of an antilinear action; it never
repairs a broken algebra relation or independently polar-decomposes generators.
"""
import numpy as np
from scipy.linalg import eigh

from .backend import FiniteRepresentation, check_zero
from .numerics import Ball, EPS, Inconclusive, frob, gamma, identity, up


def _adjoint(a):
    return a.conj().T


def _scale_metric(q):
    """Keep the positive metric Hermitian and at mean eigenvalue one."""
    q = (q + _adjoint(q)) / 2
    scale = float(np.trace(q).real) / len(q)
    if not np.all(np.isfinite(q)) or not np.isfinite(scale) or scale <= 0:
        raise Inconclusive("nonfinite or nonpositive invariant metric")
    return q / scale


def _algebra_average(backend, rep, q):
    """Impose the star condition for the ENTIRE graded algebra.

    For c^2=1, (Q+c*Qc)/2 makes c an isometry. The conjugations for the
    mutually anticommuting reference/Clifford generators commute, so one pass
    is the full Clifford average. Orthogonal Clifford covariance ensures that
    the subsequent finite-group average preserves these adjoint relations.
    Antilinear elements conjugate the pulled-back Hermitian form.
    """
    for c in [rep.reference, *rep.clifford]:
        q = (q + _adjoint(c.value) @ q @ c.value) / 2
    total = np.zeros_like(q, dtype=complex)
    for anti, u in zip(backend.anti, rep.groups):
        term = _adjoint(u.value) @ q @ u.value
        total += term.conj() if anti else term
    return _scale_metric(total / backend.order)


def _metric_residual(backend, rep, q, h):
    """Relative residual of all required adjoint identities in the Q metric."""
    qnorm = np.linalg.norm(q)
    residual = 0.
    for a in [rep.reference, *rep.clifford] + ([] if h is None else [h]):
        residual = max(residual, np.linalg.norm(_adjoint(a.value) @ q - q @ a.value)
                       / (qnorm * max(1., np.linalg.norm(a.value))))
    for anti, u in zip(backend.anti, rep.groups):
        rhs = q.conj() if anti else q
        residual = max(residual, np.linalg.norm(_adjoint(u.value) @ q @ u.value - rhs)
                       / (qnorm * max(1., np.linalg.norm(u.value)**2)))
    return float(residual)


def _hamiltonian_projection(h, tolerance):
    """Positive projection onto H*Q=QH for a real diagonalizable H.

    Pinching the metric in H's eigenbasis preserves positivity. Degenerate
    eigenspaces stay together. This is used only if the algebra metric alone
    does not make H self-adjoint; H need not commute with the reference.
    """
    values, vectors = np.linalg.eig(h.value)
    scale = max(1., np.linalg.norm(h.value))
    if np.max(np.abs(values.imag)) > tolerance * scale:
        raise ValueError("Hamiltonian cannot be self-adjoint: nonreal spectrum")
    condition = float(np.linalg.cond(vectors))
    if not np.isfinite(condition) or condition * EPS * len(values) > tolerance:
        raise Inconclusive("Hamiltonian eigenbasis is singular or ill-conditioned for a common metric")
    order = np.argsort(values.real)
    vectors = vectors[:, order]
    values = values.real[order]
    inverse = np.linalg.inv(vectors)
    threshold = 64 * EPS * len(values) * condition * scale
    blocks = []
    start = 0
    for i in range(1, len(values) + 1):
        if i == len(values) or abs(values[i] - values[start]) > threshold:
            blocks.append(slice(start, i))
            start = i

    def project(q):
        inner = _adjoint(vectors) @ q @ vectors
        diagonal = np.zeros_like(inner)
        for block in blocks:
            diagonal[block, block] = inner[block, block]
        return _scale_metric(_adjoint(inverse) @ diagonal @ inverse)
    return project


def prepare_star_representation(backend, rep, hamiltonian=None, *, rtol=1e-8, atol=1e-10):
    """Return (representation, Hamiltonian, diagnostics) in one orthonormal basis.

    Already valid star inputs are returned unchanged. Otherwise all algebraic
    relations are checked before metric averaging. A supplied H uses the same
    metric: when needed, alternate the algebra and H projections (at most 256
    passes). For a compatible positive metric these are, after a conceptual
    star-basis change, orthogonal conditional expectations; their product
    converges to their intersection. The numerical iteration is bounded and
    returns Inconclusive if it cannot resolve that intersection or positivity.

    The basis change is a module isomorphism, retaining the complete-WA grading
    convention. Diagnostics are numerical, not an interval certificate. Inputs
    and backend canonical data are never mutated.
    """
    h = hamiltonian
    if h is not None and not isinstance(h, Ball):
        h = Ball(h)
    try:
        backend.validate(rep)
        if h is not None:
            check_zero(h - h.adjoint(), "Hamiltonian is not self-adjoint")
        return rep, h, dict(applied=False)
    except ValueError:
        # Failure of a star identity must not hide a bad projective/Clifford
        # representation. Those relations are independent of the inner product.
        backend.validate(rep, check_star=False)

    n = rep.reference.shape[0]
    tolerance = max(rtol, atol)
    target = min(tolerance / 10, max(64 * n * EPS, 1e-13))
    q = _algebra_average(backend, rep, np.eye(n, dtype=complex))
    residual = _metric_residual(backend, rep, q, h)
    iterations = 0
    if h is not None and residual > target:
        project_h = _hamiltonian_projection(h, tolerance)
        for iterations in range(1, 257):
            q = _algebra_average(backend, rep, project_h(q))
            residual = _metric_residual(backend, rep, q, h)
            if residual <= target:
                break
        else:
            raise Inconclusive("common star metric for the representation and Hamiltonian did not converge")
    if not np.isfinite(residual) or residual > tolerance:
        raise Inconclusive("invariant metric has unresolved adjoint residuals")

    values, vectors = eigh(q)
    if values[0] <= 0:
        raise Inconclusive("invariant metric is not numerically positive definite")
    condition = float(values[-1] / values[0])
    if not np.isfinite(condition) or condition * EPS * n > tolerance:
        raise Inconclusive("invariant metric is too ill-conditioned to unitarize")
    # C*QC=1; use the same C for the full representation and the supplied H.
    c = (vectors / np.sqrt(values)) @ _adjoint(vectors)
    inverse = (vectors * np.sqrt(values)) @ _adjoint(vectors)
    basis_residual = max(np.linalg.norm(inverse @ c - np.eye(n)),
                         np.linalg.norm(_adjoint(c) @ q @ c - np.eye(n)))
    if not np.isfinite(basis_residual) or basis_residual > tolerance:
        raise Inconclusive("numerical square-root basis change is unresolved")
    rounding = gamma(32 * n) * max(1., np.sqrt(condition))
    cb = Ball(c, rounding * frob(c))
    ib = Ball(inverse, rounding * frob(inverse))

    def move(a, anti=False):
        return ib @ a @ (cb.conjugate() if anti else cb)

    result = FiniteRepresentation(move(rep.reference), [move(a) for a in rep.clifford],
                                  [move(a, anti) for a, anti in zip(rep.groups, backend.anti)])
    moved_h = None if h is None else move(h)
    # A bounded numerical metric iteration may leave a small residual. Record
    # this as numerical uncertainty only after independently bounding the
    # actual transformed star defects; never inflate errors for broken input.
    defects = [np.linalg.norm(a.value - _adjoint(a.value)) for a in [result.reference, *result.clifford]]
    defects += [np.linalg.norm(_adjoint(u.value) @ u.value - np.eye(n)) for u in result.groups]
    star_residual = float(max(defects, default=0.))
    h_residual = 0. if moved_h is None else float(np.linalg.norm(moved_h.value - _adjoint(moved_h.value)))
    scale = max(1., 0. if moved_h is None else np.linalg.norm(moved_h.value))
    # A large energy scale must not enlarge the uncertainty of the algebra.
    if star_residual > tolerance or h_residual > tolerance * scale:
        raise Inconclusive("transformed representation failed numerical star checks")
    for a in [result.reference, *result.clifford, *result.groups]:
        a.error += star_residual
    if moved_h is not None:
        moved_h.error += h_residual
    backend.validate(result)
    if moved_h is not None:
        check_zero(moved_h - moved_h.adjoint(), "transformed Hamiltonian is not self-adjoint")
    # Keep operator-norm bounds after normalization. A Frobenius bound grows
    # like sqrt(n) and would needlessly amplify later Morita error estimates.
    # The measured square defect gives a bound without assuming exact unitarity.
    for a in [result.reference, *result.clifford, *result.groups]:
        defect = a.adjoint() @ a - identity(n)
        a.bound = min(a.norm, up(np.sqrt(1 + frob(defect.value) + defect.error)))
    # Canonical models also have exported commutant matrices. Their consumer
    # must transport those matrices by this SAME change of basis.
    result._star_basis_change = (cb, ib)
    diagnostics = dict(applied=True, method="common-star-metric", metric_condition=condition,
                       metric_residual=residual, star_residual=star_residual,
                       hamiltonian_star_residual=h_residual,
                       basis_residual=float(basis_residual), iterations=iterations)
    return result, moved_h, diagnostics
