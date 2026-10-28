"""Ordinary finite numerical classification in complete GAP coordinates.

Integer coordinates use inertia. Two-torsion coordinates use the full RS-10
reference spectral window; an occupied-state difference is not substituted.
No eigenvalue error certificate or size-path certificate is generated.
"""
import math
import time
import numpy as np
from scipy.linalg import eigh


def classify_finite(backend, finite, *, max_dimension=4096, rtol=1e-8, atol=1e-10):
    """Return a numerical finite label, or an explicit unresolved status.

    max_dimension limits each real regular matrix before any dense allocation.
    R, lattice size, and all symmetry components are fixed by ``finite``.
    """
    if isinstance(max_dimension, bool) or not isinstance(max_dimension, int) or max_dimension < 1:
        raise ValueError('max_dimension must be a positive integer')
    if any(not math.isfinite(t) or t < 0 for t in (rtol, atol)) or max(rtol, atol) == 0:
        raise ValueError('finite nonnegative tolerances, at least one positive, are required')
    started = time.perf_counter()
    coordinates = [0] * len(backend.moduli)
    reports = []
    components = finite.components
    inventory = [c.algebra.component for c in components]
    if sorted(inventory) != list(range(len(backend.moduli))):
        raise ValueError('finite system must contain each GAP factor exactly once')

    def result(status, **details):
        return dict(status=status, components=reports, certified=False,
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
                     reference_copies=len(component.parities))
        reports.append(entry)
        if gap <= tolerance:
            return result('near_zero', gap_estimate=gap, tolerance=tolerance)
        if backend.moduli[i] == 0:
            positive = int(np.count_nonzero(values > 0))
            if positive % d:
                return result('numerical_failure', reason='inertia is not a whole simple multiplicity')
            coordinates[i] = int(np.count_nonzero(component.parities > 0))-positive//d
            entry.update(reader='ordinary Hermitian inertia', positive_eigenvalues=positive)
        elif backend.moduli[i] == 2:
            mass = (vectors*np.sign(values)) @ vectors.conj().T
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
