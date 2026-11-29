"""Official real-space entry: uniform upper hemisphere and finite class."""
from dataclasses import dataclass
import time
import numpy as np
from scipy.sparse import csr_matrix
from .backend import check_zero
from .core import BottMap, Result
from .classification import classify_finite
from .geometry import LocalInput, site_permutations, _positive_integer
from .matrices import SparseBall
from .morita import assemble_orbits, ReducedComponent, SimpleCommutant
from .numerics import Ball, IV, Inconclusive, interval_float, kron
from .parameterization import HemisphereParameterization


@dataclass
class FiniteSystem:
    components: list
    sites: list
    radius: float
    internal_dimension: int
    reconstruction_error: float
    assembly: dict


def assemble_hemisphere(backend, model, *, R, max_sites=20000,
                        max_orbit_dimension=2048, max_queries=1000000,
                        max_neighbors=4096):
    """Assemble m_xy=sqrt(k0(x)k0(y)) K_xy+delta_xy e_tilde(v(x)).

    Only sites with |x|<R enter. Boundary and exterior hopping vanishes
    exactly, leaving the direction-dependent onsite Clifford blocks outside.
    This is not the original endpoint-arithmetic-average Disc matrix.
    """
    started = time.perf_counter()
    _positive_integer(max_sites, 'max_sites')
    _positive_integer(max_orbit_dimension, 'max_orbit_dimension')
    theta = HemisphereParameterization(R, backend.dimension)
    bott = BottMap(backend, model)
    data = LocalInput(backend, model, theta, max_queries=max_queries, max_neighbors=max_neighbors)
    sites = [x for x in data.sites(theta.radius, max_sites) if theta.contains(x)]
    permutations = site_permutations(data, sites)
    index = {x: i for i, x in enumerate(sites)}
    neighbors = [[index[y] for y in data.neighbors(x) if y in index] for x in sites]
    adjacency = [set(row) for row in neighbors]
    for permutation in permutations:
        for i, row in enumerate(neighbors):
            if any(permutation[j] not in adjacency[permutation[i]] for j in row):
                raise ValueError('neighbor enumeration is not equivariant')
            if any(i not in adjacency[j] for j in row):
                raise ValueError('neighbor enumeration is not symmetric')
    fields = [theta.fields(x) for x in sites]
    masses = []
    for t, s, direction in fields:
        mass = Ball(np.zeros((bott.size, bott.size)))
        for generator, coordinate in zip(bott.plus, direction):
            value, error = interval_float(s*coordinate)
            mass = mass+generator.scale(value, error)
        masses.append(mass)
    checked = set()
    calls = 0

    def sample(i, j):
        nonlocal calls
        calls += 1
        source = data.hermitian(sites[i], sites[j])
        for g, operator in enumerate(bott.source_groups):
            target = data.query(sites[permutations[g][i]], sites[permutations[g][j]])
            key = (g, source.value.tobytes(), source.error, target.value.tobytes(), target.error)
            if key not in checked:
                raw = source.conjugate() if backend.anti[g] else source
                check_zero(operator@raw@operator.adjoint()-target.scale(-1 if backend.odd[g] else 1),
                           'queried Hamiltonian violates physical symmetry')
                checked.add(key)
        weight, error = interval_float(IV.sqrt(fields[i][0]*fields[j][0]))
        block = kron(bott.grade, source).scale(weight, error)
        return block+masses[i] if i == j else block

    if sites:
        components, mismatch, report = assemble_orbits(backend, bott, permutations,
            neighbors, sample, max_orbit_dimension=max_orbit_dimension, storage='sparse')
    else:
        components, mismatch, report = [], 0., dict(orbit_count=0, full_matrix_allocated=False)
    present = {c.algebra.component for c in components}
    for i in range(len(backend.moduli)):
        if i not in present:
            components.append(ReducedComponent(SimpleCommutant(backend, i),
                SparseBall(csr_matrix((0, 0)), 0.), np.array([], int),
                np.array([], int), np.array([], int)))
    components.sort(key=lambda c: c.algebra.component)
    report.update(sites=len(sites), original_dimension=len(sites)*bott.size,
        internal_dimension=bott.size, component_dimensions=[c.matrix.shape[0] for c in components],
        component_nnz=[int(c.matrix.value.nnz) for c in components],
        parameterization=theta.description(), local_queries=data.query_count,
        physical_symmetry_checks=len(checked), sampled_edges=calls,
        all_original_symmetries_retained=True, extra_symmetry_added=False,
        original_endpoint_average=False, certified=False,
        total_assembly_seconds=time.perf_counter()-started)
    return FiniteSystem(components, sites, theta.radius, bott.size, mismatch, report)


def classify_real_space(backend, model, *, R, max_dimension=4096, rtol=1e-8,
                        atol=1e-10, max_sites=20000, max_orbit_dimension=2048,
                        max_queries=1000000, max_neighbors=4096):
    """Compute a finite numerical class at R; no safety or stability certificate.

    Run at several radii to compare numerical labels. Repeated labels are an
    observation, not proof of the infinite-system classification conjecture.
    """
    diagnostics = dict(model=model.name, R=float(R), certified=False, finite_only=True,
                       pipeline='uniform upper hemisphere -> full Morita components -> numerical finite class')
    try:
        finite = assemble_hemisphere(backend, model, R=R, max_sites=max_sites,
            max_orbit_dimension=max_orbit_dimension, max_queries=max_queries,
            max_neighbors=max_neighbors)
        diagnostics['assembly'] = finite.assembly
        numerical = classify_finite(backend, finite, max_dimension=max_dimension, rtol=rtol, atol=atol)
        diagnostics['numerical'] = {k: v for k, v in numerical.items() if k not in ('label', 'status')}
        return Result(numerical['status'], numerical.get('label'), finite, diagnostics)
    except Inconclusive as error:
        diagnostics['reason'] = str(error)
        status = 'resource_limit' if any(s in str(error) for s in ('budget', 'resource limit')) else 'unresolved'
        return Result(status, diagnostics=diagnostics)
