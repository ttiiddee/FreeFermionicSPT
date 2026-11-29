"""Ordinary finite numerical classification in complete GAP coordinates.

Integer coordinates use inertia. Two-torsion coordinates use the full RS-10
reference spectral window; an occupied-state difference is not substituted.
No eigenvalue error certificate or size-path certificate is generated.
"""
import math
import time
import numpy as np
from scipy.linalg import eigh


def classify_finite(backend, finite, *, max_dimension=4096, rtol=1e-8, atol=1e-10,
                    flat=False):
    """Return a numerical finite label, or an explicit unresolved status.

    max_dimension limits each real regular matrix before any dense allocation.
    R, lattice size, and all symmetry components are fixed by ``finite``.
    flat=True checks involutions and skips the Hamiltonian eigendecomposition:
    integer coordinates use traces; two-torsion still uses the RS-10 window.
    """
    if isinstance(max_dimension, bool) or not isinstance(max_dimension, int) or max_dimension < 1:
        raise ValueError('max_dimension must be a positive integer')
    if any(not math.isfinite(t) or t < 0 for t in (rtol, atol)) or max(rtol, atol) == 0:
        raise ValueError('finite nonnegative tolerances, at least one positive, are required')
    if not isinstance(flat, bool):
        raise ValueError('flat must be boolean')
    started = time.perf_counter()
    coordinates = [0] * len(backend.moduli)
    reports = []
    components = finite.components
    inventory = [c.algebra.component for c in components]
    if sorted(inventory) != list(range(len(backend.moduli))):
        raise ValueError('finite system must contain each GAP factor exactly once')

    def result(status, **details):
        return dict(status=status, components=reports, certified=False, flat_input=flat,
                    seconds=time.perf_counter()-started, **details)

    for component in components:
        a = component.matrix.value
        n = a.shape[0]
        if not n:
            continue
        if a.shape != (n, n):
            raise ValueError('finite component must be square')
        if n > max_dimension:
            return result('resource_limit', component=component.algebra.component,
                          required_dimension=n, max_dimension=max_dimension)
        a = a.toarray() if hasattr(a, 'toarray') else np.asarray(a)
        if not np.all(np.isfinite(a)):
            return result('numerical_failure', reason='nonfinite finite matrix')
        norm = float(np.max(np.sum(np.abs(a), axis=1)))
        tolerance = max(atol, rtol * max(1., norm))
        symmetry_error = float(np.max(np.abs(a-a.conj().T)))
        if symmetry_error > tolerance:
            raise ValueError('finite matrix is not numerically Hermitian')
        a = (a+a.conj().T)/2
        i, d = component.algebra.component, component.algebra.dimension
        if n != len(component.parities)*d:
            raise ValueError('finite component does not have whole reference multiplicities')
        if flat:
            # Matrix multiplication replaces spectral flattening. Check the
            # reduced representation too, since the Morita basis is numerical.
            residual = float(np.max(np.sum(np.abs(a @ a-np.eye(n)), axis=1)))
            if not math.isfinite(residual) or residual >= 1 or residual > tolerance:
                raise ValueError('flat Hamiltonian is not an involution within tolerance')
            gap = math.sqrt(1-residual)
        else:
            try:
                if backend.moduli[i] == 2:
                    values, vectors = eigh(a, driver='evr', check_finite=True)
                else:
                    values = eigh(a, eigvals_only=True, driver='evr', check_finite=True)
            except np.linalg.LinAlgError as error:
                return result('numerical_failure', reason=str(error), component=i)
            gap = float(np.min(np.abs(values)))
        entry = dict(component=i, dimension=n, regular_division_dimension=d,
                     gap_estimate=gap, tolerance=tolerance,
                     reference_copies=len(component.parities),
                     hamiltonian_eigendecomposition=not flat)
        if flat:
            entry.update(involution_residual=residual,
                         gap_estimate_method='involution residual')
        reports.append(entry)
        if gap <= tolerance:
            return result('near_zero', gap_estimate=gap, tolerance=tolerance)
        if backend.moduli[i] == 0:
            if flat:
                # For a self-adjoint involution, n_+=(n+Tr(a))/2.
                raw_positive = (n+float(np.trace(a).real))/2
                positive = round(raw_positive)
                # |lambda-sign(lambda)| <= residual/(1+gap). Do not
                # round a large accumulated trace error to a spurious class.
                trace_error = n*residual/(2*(1+gap)) + np.finfo(float).eps*n*max(1., norm)
                if trace_error >= .25:
                    return result('unresolved', reason='flat trace has insufficient integer resolution',
                                  trace_error_estimate=trace_error)
                trace_tolerance = max(1e-7, trace_error)
                if positive < 0 or positive > n or abs(raw_positive-positive) > trace_tolerance:
                    return result('numerical_failure', reason='flat trace does not resolve an integer multiplicity')
            else:
                positive = int(np.count_nonzero(values > 0))
            if positive % d:
                return result('numerical_failure', reason='inertia is not a whole simple multiplicity')
            coordinates[i] = int(np.count_nonzero(component.parities > 0))-positive//d
            entry.update(reader='flat involution trace' if flat else 'ordinary Hermitian inertia',
                         positive_eigenvalues=positive)
            if flat:
                entry['trace_error_estimate'] = trace_error
        elif backend.moduli[i] == 2:
            mass = a if flat else (vectors*np.sign(values)) @ vectors.conj().T
            reference = np.kron(np.diag(component.parities), component.algebra.grading.value)
            comparison = (reference@mass+mass@reference)/2
            comparison = (comparison+comparison.conj().T)/2
            try:
                spectrum = eigh(comparison, eigvals_only=True, driver='evr', check_finite=True)
            except np.linalg.LinAlgError as error:
                return result('numerical_failure', reason=str(error), component=i)
            cuts = [-.75, -.5, -.25, 0., .25, .5, .75]
            cut = max(cuts, key=lambda t: float(np.min(np.abs(spectrum-t))))
            separation = float(np.min(np.abs(spectrum-cut)))
            if separation <= max(1e-7, 10*max(rtol, atol)):
                return result('window_unresolved', cut_separation=separation)
            rank = int(np.count_nonzero(spectrum < cut))
            if rank % d:
                return result('numerical_failure', reason='RS-10 rank is not a whole simple multiplicity')
            coordinates[i] = (rank//d) % 2
            entry.update(reader='full RS-10 reference window', cut=cut,
                         cut_separation=separation, window_rank=rank)
        else:
            entry['reader'] = 'trivial factor, gap checked'
    if not reports:
        return result('empty_window', reason='no active finite degrees of freedom')
    label = dict(coordinates=coordinates, moduli=backend.moduli,
                 method='GAP simple-module Morita reduction', convention='reference-flip',
                 is_zero=all(c == 0 for c in coordinates))
    return result('classified', label=label, gap_estimate=min(row['gap_estimate'] for row in reports))
